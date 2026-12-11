import csv
import math
import re
import shlex
import sys
from pathlib import Path

PACKAGE_DIR = config["package_dir"]
sys.path.insert(0, str(Path(PACKAGE_DIR) / "workflow" / "scripts"))
from pg_aggregate import validate_bin_names

PG_PRODIGAL_MODULE = str(config["PRODIGAL_MODULE"])
PG_MMSEQS_MODULE = str(config["MMSEQS2_MODULE"])
PG_MIN_GENOMES = int(config.get("PANGENOME_MIN_GENOMES", 5))
PG_BATCH_SIZE = int(config.get("PANGENOME_BATCH_GENOMES", 60))

# Fixed paths of the checkpoint tables and of the optional quality table. The
# shell blocks use these through params, never through named lookups of
# checkpoint-dependent inputs: inside the Slurm job's own Snakemake process
# those inputs are still unresolved (<TBD>) and named lookups can misresolve.
PG_CLUSTERS_TSV = f"{OUTPUT_DIR}/profiling_pangenomes/clusters.tsv"
PG_BATCHES_TSV = f"{OUTPUT_DIR}/profiling_pangenomes/batches.tsv"
PG_METADATA = f"{OUTPUT_DIR}/cataloging/final/all_bin_metadata.csv"
PG_METADATA_ARG = "--metadata " + shlex.quote(PG_METADATA) if (QUALITY_FILE or not IGNORE_QUALITY) else ""


def pg_enabled(key):
    return str(config.get(key, True)).strip().lower() in ("true", "1", "yes", "on")


def pg_table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pg_checkpoint(wildcards):
    return checkpoints.pg_clusters.get().output


def pg_batches(wildcards):
    result = pg_checkpoint(wildcards)
    return [f"{OUTPUT_DIR}/profiling_pangenomes/batches/{row['batch']}.done" for row in pg_table(result.batches)]


def pg_batch_proteins(wildcards):
    result = pg_checkpoint(wildcards)
    selected = next(row['clusters'].split(',') for row in pg_table(result.batches) if row['batch'] == wildcards.batch)
    names = [name for row in pg_table(result.clusters) if row['cluster'] in selected for name in row['genomes'].split(',')]
    return [f"{OUTPUT_DIR}/profiling_pangenomes/prodigal/{name}.faa" for name in names]


rule pg_prodigal:
    input: lambda wildcards: BINS_TO_FILES[wildcards.bin]
    output:
        aa=f"{OUTPUT_DIR}/profiling_pangenomes/prodigal/{{bin}}.faa",
        nt=f"{OUTPUT_DIR}/profiling_pangenomes/prodigal/{{bin}}.fna"
    wildcard_constraints: bin="[A-Za-z0-9._-]+"
    log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/prodigal_{{bin}}.log"
    params: prodigal_module=PG_PRODIGAL_MODULE
    threads: 1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 5)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb / 10)) * 2 ** (attempt - 1))
    shell:
        r"""
        mkdir -p $(dirname {output.aa:q}) $(dirname {log:q})
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/pg_prodigal.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        module purge
        module load {params.prodigal_module}
        if [[ {input:q} == *.gz ]]; then gzip -dc {input:q} > "$tmp/genome.fa"; else cp {input:q} "$tmp/genome.fa"; fi
        b={wildcards.bin:q}
        prodigal -q -o /dev/null -i "$tmp/genome.fa" -a "$tmp/aa" -d "$tmp/nt" > {log:q} 2>&1
        sed "s/^>/>${{b}}^/" "$tmp/aa" > {output.aa:q}.tmp
        sed "s/^>/>${{b}}^/" "$tmp/nt" > {output.nt:q}.tmp
        mv {output.aa:q}.tmp {output.aa:q}
        mv {output.nt:q}.tmp {output.nt:q}
        """


checkpoint pg_clusters:
    input: Cdb=lambda wildcards: checkpoints.dereplicate.get().output.Cdb
    output:
        clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters.tsv",
        batches=f"{OUTPUT_DIR}/profiling_pangenomes/batches.tsv"
    log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/clusters.log"
    threads: 1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(15 * 2 ** (attempt - 1))
    localrule: True
    run:
        if PG_BATCH_SIZE < 1:
            raise ValueError("PANGENOME_BATCH_GENOMES must be positive")
        def norm(value):
            value = os.path.basename(str(value))
            return re.sub(r'\.(fa|fna|fasta)$', '', re.sub(r'\.gz$', '', value, flags=re.I), flags=re.I)
        validate_bin_names(BINS_TO_FILES)
        mapping = {}
        for name, path in BINS_TO_FILES.items():
            key = norm(path)
            if key in mapping:
                raise ValueError(f"Ambiguous genome filename: {key}")
            mapping[key] = name
        groups = {}
        cluster_ids = {}
        with open(input.Cdb, newline='') as handle:
            for row in csv.DictReader(handle):
                cluster = 'C' + re.sub(r'[^A-Za-z0-9]', '_', row['secondary_cluster'])
                if cluster in cluster_ids and cluster_ids[cluster] != row['secondary_cluster']:
                    raise ValueError(f"Cluster names collide after sanitizing: {cluster}")
                cluster_ids[cluster] = row['secondary_cluster']
                key = norm(row['genome'])
                if key not in mapping:
                    raise ValueError(f"Genome in Cdb has no matching bin file: {row['genome']}")
                name = mapping[key]
                groups.setdefault(cluster, []).append(name)
        if not groups:
            raise ValueError('dRep produced no clusters')
        Path(output.clusters).parent.mkdir(parents=True, exist_ok=True)
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        with open(str(output.clusters) + '.tmp', 'w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n'); writer.writerow(['cluster', 'n_genomes', 'genomes'])
            for name, genomes in sorted(groups.items()): writer.writerow([name, len(genomes), ','.join(sorted(genomes))])
        batches, current, count = [], [], 0
        for name, genomes in sorted(groups.items()):
            if len(genomes) < PG_MIN_GENOMES: continue
            if current and count + len(genomes) > PG_BATCH_SIZE:
                batches.append(current); current, count = [], 0
            current.append(name); count += len(genomes)
        if current: batches.append(current)
        if PG_PROFILE and not batches:
            raise ValueError(f"--pangenome-profile needs at least one species cluster with >= {PG_MIN_GENOMES} genomes")
        with open(str(output.batches) + '.tmp', 'w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n'); writer.writerow(['batch', 'clusters'])
            for i, batch in enumerate(batches, 1): writer.writerow([f'B{i:06d}', ','.join(batch)])
        os.replace(str(output.clusters) + '.tmp', output.clusters)
        os.replace(str(output.batches) + '.tmp', output.batches)
        Path(log[0]).write_text(f'{len(groups)} clusters, {len(batches)} batches\n')


rule pg_families_batch:
    input:
        clusters=PG_CLUSTERS_TSV,
        batches=PG_BATCHES_TSV,
        proteins=pg_batch_proteins,
        metadata=PG_METADATA if PG_METADATA_ARG else []
    output: f"{OUTPUT_DIR}/profiling_pangenomes/batches/{{batch}}.done"
    wildcard_constraints: batch="B[0-9]+"
    log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/batch_{{batch}}.log"
    params:
        module=PG_MMSEQS_MODULE,
        script=f"{PACKAGE_DIR}/workflow/scripts/pg_run_batch.py",
        prodigal=f"{OUTPUT_DIR}/profiling_pangenomes/prodigal",
        clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters",
        clusters_table=PG_CLUSTERS_TSV,
        batches_table=PG_BATCHES_TSV,
        metadata=PG_METADATA_ARG,
        options=' '.join('--' + key + ' ' + shlex.quote(str(config.get(config_key, default))) for key, config_key, default in [('min-homology','PANGENOME_MIN_HOMOLOGY',.3), ('identity','PANGENOME_IDENTITY',.8), ('coverage','PANGENOME_COVERAGE',.8), ('cov-mode','PANGENOME_COV_MODE',0), ('sensitivity','PANGENOME_SENSITIVITY',7.5), ('core','PANGENOME_CORE',.95), ('softcore','PANGENOME_SOFTCORE',.9), ('shell','PANGENOME_SHELL',.15), ('core-alpha','PANGENOME_CORE_ALPHA',.05), ('min-genomes','PANGENOME_MIN_GENOMES',5)]) + ' ' + ' '.join('--' + name for name, key in [('merge-fragments','PANGENOME_MERGE_FRAGMENTS'), ('split-paralogs','PANGENOME_SPLIT_PARALOGS'), ('flag-contamination','PANGENOME_FLAG_CONTAMINATION')] if pg_enabled(key))
    threads: 8
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(4096, int(1024 + input.size_mb * 12)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(90, int(input.size_mb * 0.25)) * 2 ** (attempt - 1))
    conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
    shell:
        """
        mkdir -p $(dirname {log:q})
        module purge
        module load {params.module}
        ${{CONDA_PREFIX}}/bin/python {params.script:q} --clusters {params.clusters_table:q} --batches {params.batches_table:q} --batch {wildcards.batch:q} --prodigal {params.prodigal:q} {params.metadata} --memory-mb {resources.mem_mb} --output {params.clusters:q} --done {output:q} --threads {threads} {params.options} > {log:q} 2>&1
        """


rule pg_aggregate:
    input:
        clusters=PG_CLUSTERS_TSV,
        batches=pg_batches,
        metadata=PG_METADATA if PG_METADATA_ARG else []
    output:
        families=f"{OUTPUT_DIR}/profiling_pangenomes/final/families.tsv.xz",
        summary=f"{OUTPUT_DIR}/profiling_pangenomes/final/summary.tsv",
        genes=f"{OUTPUT_DIR}/profiling_pangenomes/final/genes.tsv.xz"
    log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/aggregate.log"
    params:
        script=f"{PACKAGE_DIR}/workflow/scripts/pg_aggregate.py",
        clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters",
        out=f"{OUTPUT_DIR}/profiling_pangenomes/final",
        clusters_table=PG_CLUSTERS_TSV,
        metadata=PG_METADATA_ARG,
        min_genomes=PG_MIN_GENOMES
    threads: 1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 5)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb)) * 2 ** (attempt - 1))
    conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
    shell:
        """
        mkdir -p $(dirname {log:q})
        ${{CONDA_PREFIX}}/bin/python {params.script:q} --clusters {params.clusters_table:q} --input {params.clusters:q} --output {params.out:q} --min-genomes {params.min_genomes} {params.metadata} > {log:q} 2>&1
        """


PG_PROFILE = str(config.get("PANGENOME_PROFILE", False)).strip().lower() in ("true", "1", "yes", "on")
if PG_PROFILE:
    PG_DECOYS_MODE = str(config.get("PANGENOME_DECOYS", "related")).strip().lower()
    PG_DECOYS_MODE = {"true": "all", "false": "none"}.get(PG_DECOYS_MODE, PG_DECOYS_MODE)
    if PG_DECOYS_MODE not in ("all", "related", "none"):
        raise ValueError("PANGENOME_DECOYS must be all, related or none (or True or False)")
    PG_CATALOGUE_DIR = f"{OUTPUT_DIR}/profiling_pangenomes/catalogue"
    PG_PROFILE_DIR = f"{OUTPUT_DIR}/profiling_pangenomes/profile"
    PG_GENOME_CATALOGUE = f"{OUTPUT_DIR}/profiling_genomes/catalogue/genome_catalogue.fna"
    PG_WDB = f"{OUTPUT_DIR}/profiling_genomes/drep/data_tables/Wdb.csv"
    PG_CDB = f"{OUTPUT_DIR}/profiling_genomes/drep/data_tables/Cdb.csv"
    PG_NR_IDENTITY = float(config.get("PANGENOME_NR_IDENTITY", 0.99))
    PG_MIN_READ_IDENTITY = float(config.get("PANGENOME_MIN_READ_IDENTITY", 0.95))
    PG_MIN_COPY_NUMBER = float(config.get("PANGENOME_MIN_COPY_NUMBER", 0.35))
    PG_MIN_CORE_DEPTH = float(config.get("PANGENOME_MIN_CORE_DEPTH", 3.0))
    PG_MIN_CORE_BREADTH = float(config.get("PANGENOME_MIN_CORE_BREADTH", 0.5))
    PG_MIN_BREADTH = float(config.get("PANGENOME_MIN_BREADTH", 0.25))
    PG_CORE_MIN_FREQUENCY = float(config.get("PANGENOME_CORE_MIN_FREQUENCY", 0.95))
    PG_MIN_SHORT_BREADTH = float(config.get("PANGENOME_MIN_SHORT_BREADTH", 0.75))
    PG_MIN_SAMPLES = int(config.get("PANGENOME_PROFILE_MIN_SAMPLES", 1))
    for name, value, valid in (
        ("PANGENOME_NR_IDENTITY", PG_NR_IDENTITY, 0.9 < PG_NR_IDENTITY <= 1),
        ("PANGENOME_MIN_READ_IDENTITY", PG_MIN_READ_IDENTITY, 0 < PG_MIN_READ_IDENTITY <= 1),
        ("PANGENOME_MIN_COPY_NUMBER", PG_MIN_COPY_NUMBER, PG_MIN_COPY_NUMBER > 0),
        ("PANGENOME_MIN_CORE_DEPTH", PG_MIN_CORE_DEPTH, PG_MIN_CORE_DEPTH >= 0),
        ("PANGENOME_MIN_CORE_BREADTH", PG_MIN_CORE_BREADTH, 0 <= PG_MIN_CORE_BREADTH <= 1),
        ("PANGENOME_MIN_BREADTH", PG_MIN_BREADTH, 0 <= PG_MIN_BREADTH <= 1),
        ("PANGENOME_CORE_MIN_FREQUENCY", PG_CORE_MIN_FREQUENCY, 0 < PG_CORE_MIN_FREQUENCY <= 1),
        ("PANGENOME_MIN_SHORT_BREADTH", PG_MIN_SHORT_BREADTH, 0 <= PG_MIN_SHORT_BREADTH <= 1),
    ):
        if not math.isfinite(value) or not valid:
            raise ValueError(f"Invalid profile threshold {name}: {value}")
    if PG_MIN_SAMPLES < 1:
        raise ValueError("PANGENOME_PROFILE_MIN_SAMPLES must be at least 1")

    rule pg_collect_genes:
        input: pg_batches
        output: f"{PG_CATALOGUE_DIR}/genes_all.fna"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/collect_genes.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_collect_genes.py",
            clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters",
            batches_table=PG_BATCHES_TSV,
            prodigal=f"{OUTPUT_DIR}/profiling_pangenomes/prodigal"
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, len(input) * 512) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(20, len(input) * 5) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --clusters-dir {params.clusters:q} --batches-table {params.batches_table:q} --prodigal {params.prodigal:q} --out-fna {output:q}.tmp > {log:q} 2>&1
            mv {output:q}.tmp {output:q}
            """

    rule pg_catalogue_linclust:
        input: f"{PG_CATALOGUE_DIR}/genes_all.fna"
        output: f"{PG_CATALOGUE_DIR}/nr_cluster.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/catalogue_linclust.log"
        params: module=str(config["MMSEQS2_MODULE"]), identity=PG_NR_IDENTITY
        threads: 8
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8192, int(input.size_mb * 12)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))
        shell:
            r"""
            mkdir -p $(dirname {output:q}) $(dirname {log:q})
            tmp=$(mktemp -d "$(dirname {output:q})/linclust.XXXXXX")
            trap 'rm -rf "$tmp"' EXIT
            module purge
            module load {params.module}
            mmseqs easy-linclust {input:q} "$tmp/nr" "$tmp/work" --min-seq-id {params.identity} -c 0.9 --cov-mode 1 --threads {threads} > {log:q} 2>&1
            mv "$tmp/nr_cluster.tsv" {output:q}.tmp
            mv {output:q}.tmp {output:q}
            """

    rule pg_catalogue:
        input:
            genes=f"{PG_CATALOGUE_DIR}/genes_all.fna",
            nr=f"{PG_CATALOGUE_DIR}/nr_cluster.tsv",
            genome=PG_GENOME_CATALOGUE if PG_DECOYS_MODE != "none" else [],
            wdb=PG_WDB if PG_DECOYS_MODE != "none" else [],
            clusters=PG_CLUSTERS_TSV if PG_DECOYS_MODE != "none" else [],
            cdb=PG_CDB if PG_DECOYS_MODE != "none" else [],
            batches=pg_batches
        output:
            fna=f"{PG_CATALOGUE_DIR}/catalogue.fna",
            gene_map=f"{PG_CATALOGUE_DIR}/gene2family.tsv",
            members=f"{PG_CATALOGUE_DIR}/gene_members.tsv.xz",
            decoys=f"{PG_CATALOGUE_DIR}/decoys.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/catalogue.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_make_catalogue.py",
            genes=f"{PG_CATALOGUE_DIR}/genes_all.fna",
            nr=f"{PG_CATALOGUE_DIR}/nr_cluster.tsv",
            clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters",
            batches_table=PG_BATCHES_TSV,
            genome=PG_GENOME_CATALOGUE,
            wdb=PG_WDB,
            clusters_table=PG_CLUSTERS_TSV,
            cdb=PG_CDB,
            decoys=PG_DECOYS_MODE
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, int(input.size_mb * 0.2)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(20, int(input.size_mb * 0.01)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output.fna:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --genes-fna {params.genes:q} --mmseqs-cluster {params.nr:q} --clusters-dir {params.clusters:q} --batches-table {params.batches_table:q} --genome-catalogue {params.genome:q} --wdb {params.wdb:q} --clusters-table {params.clusters_table:q} --cdb {params.cdb:q} --decoys {params.decoys:q} --out-fna {output.fna:q}.tmp --out-map {output.gene_map:q}.tmp --out-members {output.members:q}.tmp.xz --out-decoys {output.decoys:q}.tmp > {log:q} 2>&1
            mv {output.fna:q}.tmp {output.fna:q}
            mv {output.gene_map:q}.tmp {output.gene_map:q}
            mv {output.members:q}.tmp.xz {output.members:q}
            mv {output.decoys:q}.tmp {output.decoys:q}
            """

    rule pg_index:
        input: f"{PG_CATALOGUE_DIR}/catalogue.fna"
        output: index=f"{PG_CATALOGUE_DIR}/catalogue.rev.1.bt2l"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/index.log"
        params: module=str(config["BOWTIE2_MODULE"]), basename=f"{PG_CATALOGUE_DIR}/catalogue"
        threads: 8
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8192, int(input.size_mb * 4)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 0.03)) * 2 ** (attempt - 1))
        shell:
            r"""
            mkdir -p $(dirname {output.index:q}) $(dirname {log:q})
            tmp=$(mktemp -d "$(dirname {output.index:q})/index.XXXXXX")
            trap 'rm -rf "$tmp"' EXIT TERM
            module purge
            module load {params.module}
            bowtie2-build --large-index --threads {threads} {input:q} "$tmp/catalogue" > {log:q} 2>&1
            rm -f {output.index:q}
            for index in "$tmp"/catalogue*.bt2l; do
                if [[ "$index" != "$tmp/catalogue.rev.1.bt2l" ]]; then mv "$index" "$(dirname {output.index:q})/$(basename "$index")"; fi
            done
            mv "$tmp/catalogue.rev.1.bt2l" {output.index:q}
            """

    # Divergent alleles below the read identity threshold can cause false absences.
    # Reads shared by near-identical genes in different families are assigned randomly,
    # splitting depth and underestimating copy number; fraction_multimapped shows extent.
    # The [NM] filter counts mismatches per aligned read (bowtie2 end-to-end has no
    # soft clipping) and requires samtools >= 1.12; the configured module is 1.21.
    rule pg_map:
        input:
            index=f"{PG_CATALOGUE_DIR}/catalogue.rev.1.bt2l",
            r1=lambda wildcards: profiling_read(wildcards, 1),
            r2=lambda wildcards: profiling_read(wildcards, 2)
        output: f"{OUTPUT_DIR}/profiling_pangenomes/bowtie2/{{sample}}.bam"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/map_{{sample}}.log"
        params:
            bowtie2_module=str(config["BOWTIE2_MODULE"]),
            samtools_module=str(config["SAMTOOLS_MODULE"]),
            basename=f"{PG_CATALOGUE_DIR}/catalogue",
            max_divergence=f"{1 - PG_MIN_READ_IDENTITY:.8g}"
        threads: 16
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(16384 * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb / 20)) * 2 ** (attempt - 1))
        shell:
            """
            mkdir -p $(dirname {output:q}) $(dirname {log:q})
            module purge
            module load {params.bowtie2_module} {params.samtools_module}
            set -o pipefail
            bowtie2 -x {params.basename:q} -1 {input.r1:q} -2 {input.r2:q} --no-unal -p {threads} 2> {log:q} | samtools view -b -e '[NM] <= qlen * {params.max_divergence}' - 2>> {log:q} | samtools sort -@ 4 -m 1G -O BAM -o {output:q}.tmp - 2>> {log:q}
            samtools quickcheck -v {output:q}.tmp >> {log:q} 2>&1
            mv {output:q}.tmp {output:q}
            """

    rule pg_coverage:
        input: f"{OUTPUT_DIR}/profiling_pangenomes/bowtie2/{{sample}}.bam"
        output:
            bai=f"{OUTPUT_DIR}/profiling_pangenomes/bowtie2/{{sample}}.bam.bai",
            coverage=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.coverage.tsv",
            idxstats=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.idxstats.tsv",
            mapq=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.mapq.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/coverage_{{sample}}.log"
        params: module=str(config["SAMTOOLS_MODULE"])
        threads: 2
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, int(input.size_mb * 2)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb / 100)) * 2 ** (attempt - 1))
        shell:
            """
            mkdir -p $(dirname {output.coverage:q}) $(dirname {log:q})
            module purge
            module load {params.module}
            samtools index -@ {threads} {input:q} {output.bai:q}.tmp > {log:q} 2>&1
            mv {output.bai:q}.tmp {output.bai:q}
            samtools coverage {input:q} > {output.coverage:q}.tmp 2>> {log:q}
            samtools idxstats {input:q} > {output.idxstats:q}.tmp 2>> {log:q}
            samtools view -c -F 4 {input:q} > {output.mapq:q}.tmp 2>> {log:q}
            samtools view -c -F 4 -q 2 {input:q} >> {output.mapq:q}.tmp 2>> {log:q}
            mv {output.mapq:q}.tmp {output.mapq:q}
            mv {output.coverage:q}.tmp {output.coverage:q}
            mv {output.idxstats:q}.tmp {output.idxstats:q}
            """

    rule pg_profile_sample:
        input:
            coverage=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.coverage.tsv",
            gene_map=f"{PG_CATALOGUE_DIR}/gene2family.tsv"
        output:
            families=f"{PG_PROFILE_DIR}/{{sample}}.families.tsv.xz",
            species=f"{PG_PROFILE_DIR}/{{sample}}.species.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/profile_{{sample}}.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_profile_sample.py",
            coverage=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.coverage.tsv",
            gene_map=f"{PG_CATALOGUE_DIR}/gene2family.tsv",
            min_copy=PG_MIN_COPY_NUMBER,
            min_core_depth=PG_MIN_CORE_DEPTH,
            min_core_breadth=PG_MIN_CORE_BREADTH,
            min_breadth=PG_MIN_BREADTH,
            core_min_frequency=PG_CORE_MIN_FREQUENCY,
            min_short_breadth=PG_MIN_SHORT_BREADTH
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, int(input.size_mb * 5)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output.families:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --coverage {params.coverage:q} --gene-map {params.gene_map:q} --sample {wildcards.sample:q} --min-copy-number {params.min_copy} --min-core-depth {params.min_core_depth} --min-core-breadth {params.min_core_breadth} --min-breadth {params.min_breadth} --core-min-frequency {params.core_min_frequency} --min-short-breadth {params.min_short_breadth} --out-families {output.families:q}.tmp.xz --out-species {output.species:q}.tmp > {log:q} 2>&1
            mv {output.families:q}.tmp.xz {output.families:q}
            mv {output.species:q}.tmp {output.species:q}
            """

    rule pg_profile_sample_stats:
        input:
            idxstats=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.idxstats.tsv",
            gene_map=f"{PG_CATALOGUE_DIR}/gene2family.tsv",
            mapq=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.mapq.tsv",
            total_reads=f"{OUTPUT_DIR}/profiling_genomes/bowtie2/{{sample}}.totalreads"
        output: f"{PG_PROFILE_DIR}/{{sample}}.stats.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/profile_stats_{{sample}}.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_profile_stats.py",
            idxstats=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.idxstats.tsv",
            gene_map=f"{PG_CATALOGUE_DIR}/gene2family.tsv",
            mapq=f"{OUTPUT_DIR}/profiling_pangenomes/coverage/{{sample}}.mapq.tsv",
            total_reads=f"{OUTPUT_DIR}/profiling_genomes/bowtie2/{{sample}}.totalreads"
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 2)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 0.1)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --idxstats {params.idxstats:q} --gene-map {params.gene_map:q} --sample {wildcards.sample:q} --total-reads {params.total_reads:q} --mapq-counts {params.mapq:q} --out {output:q}.tmp > {log:q} 2>&1
            mv {output:q}.tmp {output:q}
            """

    rule pg_profile_merge:
        input:
            families=expand(f"{PG_PROFILE_DIR}/{{sample}}.families.tsv.xz", sample=samples),
            species=expand(f"{PG_PROFILE_DIR}/{{sample}}.species.tsv", sample=samples)
        output:
            species=f"{OUTPUT_DIR}/profiling_pangenomes/final/profile_species.tsv",
            done=f"{OUTPUT_DIR}/profiling_pangenomes/final/profile_matrices.done"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/profile_merge.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_profile_merge.py",
            families=expand(f"{PG_PROFILE_DIR}/{{sample}}.families.tsv.xz", sample=samples),
            species=expand(f"{PG_PROFILE_DIR}/{{sample}}.species.tsv", sample=samples),
            clusters=f"{OUTPUT_DIR}/profiling_pangenomes/final/profile",
            min_samples=PG_MIN_SAMPLES
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, 1024 + len(samples) * 256, int(input.size_mb * 3)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(20, len(samples) * 2, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            r"""
            mkdir -p $(dirname {output.species:q}) $(dirname {log:q})
            tmp=$(mktemp -d "$(dirname {output.species:q})/profile_merge.XXXXXX")
            trap 'rm -rf "$tmp"' EXIT
            rm -f {output.done:q}
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --families {params.families:q} --species {params.species:q} --out-species "$tmp/profile_species.tsv" --out-clusters-dir "$tmp/clusters" --min-detected-samples {params.min_samples} > {log:q} 2>&1
            for cluster_dir in "$tmp"/clusters/*; do
                if [[ -d "$cluster_dir" ]]; then
                    target={params.clusters:q}/$(basename "$cluster_dir")
                    mkdir -p "$target"
                    for matrix in "$cluster_dir"/*.tsv.xz; do mv "$matrix" "$target/$(basename "$matrix")"; done
                fi
            done
            mv "$tmp/profile_species.tsv" {output.species:q}
            printf 'complete\n' > {output.done:q}.tmp
            mv {output.done:q}.tmp {output.done:q}
            """

    rule pg_profile_stats_merge:
        input: expand(f"{PG_PROFILE_DIR}/{{sample}}.stats.tsv", sample=samples)
        output: f"{OUTPUT_DIR}/profiling_pangenomes.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/profile_stats_merge.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_profile_stats.py",
            stats=expand(f"{PG_PROFILE_DIR}/{{sample}}.stats.tsv", sample=samples)
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, len(samples) * 64, int(input.size_mb * 3)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(10, len(samples), int(input.size_mb * 0.1)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --merge {params.stats:q} --out {output:q}.tmp > {log:q} 2>&1
            mv {output:q}.tmp {output:q}
            """


# PANGENOME_ANNOTATE_CHUNKS defaults to 32 (range 1-1000; config only, no CLI
# flag). Chunk directories are keyed by this count so changing it rebuilds
# the split FASTA and hmmscan tables under the Slurm profile's mtime reruns.
PG_ANNOTATE = {source.strip().lower() for source in str(config.get("PANGENOME_ANNOTATE", "")).split(",") if source.strip()}
if PG_ANNOTATE:
    if PG_ANNOTATE - {"kegg", "pfam", "cazy"}:
        raise ValueError("PANGENOME_ANNOTATE supports only kegg, pfam and cazy")
    import importlib.util
    registry_path = Path(PACKAGE_DIR) / "database_registry.py"
    registry_spec = importlib.util.spec_from_file_location("drakkar_database_registry", registry_path)
    if registry_spec is None or registry_spec.loader is None:
        raise ImportError(f"Unable to load database registry from {registry_path}")
    database_registry = importlib.util.module_from_spec(registry_spec)
    registry_spec.loader.exec_module(database_registry)
    PG_ANNOTATING = f"{OUTPUT_DIR}/profiling_pangenomes/annotating"
    PG_REPS = f"{PG_ANNOTATING}/pg_reps.faa"
    PG_INDEX = f"{PG_ANNOTATING}/pg_reps_index.tsv"
    # Config only (no CLI flag): default 32, valid range 1-1000.
    PG_ANNOTATE_CHUNKS = int(config.get("PANGENOME_ANNOTATE_CHUNKS", 32))
    if not 1 <= PG_ANNOTATE_CHUNKS <= 1000:
        raise ValueError("PANGENOME_ANNOTATE_CHUNKS must be between 1 and 1000")
    PG_CHUNKS = [f"{index:03d}" for index in range(PG_ANNOTATE_CHUNKS)]
    PG_CHUNK_FASTA = f"{PG_ANNOTATING}/chunks_n{PG_ANNOTATE_CHUNKS}/pg_reps.{{chunk}}.faa"
    PG_SOURCE_FILES = {}
    PG_MERGE_OPTIONS = []
    if "kegg" in PG_ANNOTATE:
        PG_KEGG_CHUNK_TABLE = f"{PG_ANNOTATING}/kegg/chunks_n{PG_ANNOTATE_CHUNKS}/{{chunk}}.tsv"
        PG_KEGG_DB = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"]))
        PG_KEGG_JSON = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"], ".json"))
        PG_KEGG_CUTOFFS = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"], "_ko_list.tsv"))
        PG_SOURCE_FILES["kegg"] = f"{PG_ANNOTATING}/kegg/pg_reps.tsv"
        PG_MERGE_OPTIONS.extend(["-kegg", PG_SOURCE_FILES["kegg"], "-keggdb", PG_KEGG_JSON, "-keggcutoffs", PG_KEGG_CUTOFFS])
    if "pfam" in PG_ANNOTATE:
        PG_PFAM_CHUNK_TABLE = f"{PG_ANNOTATING}/pfam/chunks_n{PG_ANNOTATE_CHUNKS}/{{chunk}}.tsv"
        PG_PFAM_DB = str(database_registry.database_artifact_path("pfam", config["PFAM_DB"]))
        PG_PFAM_EC = str(database_registry.database_artifact_path("pfam", config["PFAM_DB"], "_ec.tsv"))
        PG_SOURCE_FILES["pfam"] = f"{PG_ANNOTATING}/pfam/pg_reps.tsv"
        PG_MERGE_OPTIONS.extend(["-pfam", PG_SOURCE_FILES["pfam"], "-ec", PG_PFAM_EC])
    if "cazy" in PG_ANNOTATE:
        PG_CAZY_DB = str(database_registry.database_artifact_path("cazy", config["CAZY_DB"]))
        PG_SOURCE_FILES["cazy"] = f"{PG_ANNOTATING}/cazy/dbCAN_hmm_results.tsv"
        PG_MERGE_OPTIONS.extend(["-cazy", PG_SOURCE_FILES["cazy"]])
    if PG_ANNOTATE & {"kegg", "pfam"}:
        PG_HMMER_MODULE = config["HMMER_MODULE"]
    PG_SOURCES = ",".join(sorted(PG_ANNOTATE))
    PG_THRESHOLDS = " ".join(f"--{flag} {shlex.quote(str(config.get(lower, config.get(upper, default))))}" for flag, lower, upper, default in [
        ("evalue", "annotation_evalue", "ANNOTATION_EVALUE", 1e-10),
        ("identity", "annotation_identity", "ANNOTATION_IDENTITY", 50.0),
        ("query-coverage", "annotation_query_coverage", "ANNOTATION_QUERY_COVERAGE", 0.5),
        ("target-coverage", "annotation_target_coverage", "ANNOTATION_TARGET_COVERAGE", 0.5)])

    rule pg_reps_faa:
        input: clusters=PG_CLUSTERS_TSV, batches=pg_batches
        output: faa=PG_REPS, index=PG_INDEX
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/reps.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/pg_representatives.py",
            clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters",
            prodigal=f"{OUTPUT_DIR}/profiling_pangenomes/prodigal",
            table=PG_CLUSTERS_TSV, batches_table=PG_BATCHES_TSV
        threads: 1
        resources:
            mem_mb=lambda wildcards, attempt: cap_mem_mb(1024 * 2 ** (attempt - 1)),
            runtime=lambda wildcards, attempt: cap_runtime(30 * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output.faa:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} --clusters-dir {params.clusters:q} --prodigal {params.prodigal:q} --clusters-table {params.table:q} --batches-table {params.batches_table:q} --out-faa {output.faa:q}.tmp --out-index {output.index:q}.tmp > {log:q} 2>&1
            mv {output.faa:q}.tmp {output.faa:q}
            mv {output.index:q}.tmp {output.index:q}
            """

    if PG_ANNOTATE & {"kegg", "pfam"}:
        rule pg_reps_split:
            input: PG_REPS
            output: expand(PG_CHUNK_FASTA, chunk=PG_CHUNKS)
            log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/reps_split.log"
            params:
                script=f"{PACKAGE_DIR}/workflow/scripts/pg_split_fasta.py",
                faa=PG_REPS, prefix=f"{PG_ANNOTATING}/chunks_n{PG_ANNOTATE_CHUNKS}/pg_reps.", chunks=PG_ANNOTATE_CHUNKS
            threads: 1
            resources:
                mem_mb=lambda wildcards, attempt: cap_mem_mb(1024 * 2 ** (attempt - 1)),
                runtime=lambda wildcards, attempt: cap_runtime(15 * 2 ** (attempt - 1))
            conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
            shell:
                """
                mkdir -p $(dirname {params.prefix:q}) $(dirname {log:q})
                ${{CONDA_PREFIX}}/bin/python {params.script:q} --fasta {params.faa:q} --chunks {params.chunks} --out-prefix {params.prefix:q} --out-suffix .faa > {log:q} 2>&1
                """

    if "kegg" in PG_ANNOTATE:
        rule pg_annotate_kegg_chunk:
            input: PG_CHUNK_FASTA
            output: PG_KEGG_CHUNK_TABLE
            wildcard_constraints: chunk="[0-9]{3}"
            log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_kegg.{{chunk}}.log"
            params: hmmer_module=PG_HMMER_MODULE, db=PG_KEGG_DB, faa=PG_CHUNK_FASTA
            threads: 4
            resources:
                mem_mb=lambda wildcards, attempt: cap_mem_mb(4096 * 2 ** (attempt - 1)),
                runtime=lambda wildcards, input, threads, attempt: cap_runtime(max(30, int(input.size_mb * 350 / threads * 1.5)) * 2 ** (attempt - 1))
            shell:
                """
                mkdir -p $(dirname {output:q}) $(dirname {log:q})
                if [ -s {params.faa:q} ]; then
                    module purge
                    module load {params.hmmer_module}
                    hmmscan --cpu {threads} -o /dev/null --tblout {output:q}.tmp -E 10 --domE 10 --noali {params.db:q} {params.faa:q} > {log:q} 2>&1
                else
                    : > {output:q}.tmp
                    : > {log:q}
                fi
                mv {output:q}.tmp {output:q}
                """

        rule pg_annotate_kegg:
            input: expand(PG_KEGG_CHUNK_TABLE, chunk=PG_CHUNKS)
            output: PG_SOURCE_FILES["kegg"]
            log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_kegg_concat.log"
            params: tables=expand(PG_KEGG_CHUNK_TABLE, chunk=PG_CHUNKS), script=f"{PACKAGE_DIR}/workflow/scripts/pg_concat_tblout.py"
            localrule: True
            threads: 1
            resources: mem_mb=lambda wildcards: cap_mem_mb(256), runtime=lambda wildcards: cap_runtime(5)
            conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
            shell:
                """
                mkdir -p $(dirname {output:q}) $(dirname {log:q})
                ${{CONDA_PREFIX}}/bin/python {params.script:q} --out {output:q} {params.tables:q} > {log:q} 2>&1
                """

    if "pfam" in PG_ANNOTATE:
        rule pg_annotate_pfam_chunk:
            input: PG_CHUNK_FASTA
            output: PG_PFAM_CHUNK_TABLE
            wildcard_constraints: chunk="[0-9]{3}"
            log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_pfam.{{chunk}}.log"
            params: hmmer_module=PG_HMMER_MODULE, db=PG_PFAM_DB, faa=PG_CHUNK_FASTA
            threads: 4
            resources:
                mem_mb=lambda wildcards, attempt: cap_mem_mb(2048 * 2 ** (attempt - 1)),
                runtime=lambda wildcards, input, threads, attempt: cap_runtime(max(30, int(input.size_mb * 250 / threads * 1.5)) * 2 ** (attempt - 1))
            shell:
                """
                mkdir -p $(dirname {output:q}) $(dirname {log:q})
                if [ -s {params.faa:q} ]; then
                    module purge
                    module load {params.hmmer_module}
                    hmmscan --cpu {threads} -o /dev/null --tblout {output:q}.tmp --cut_ga --noali {params.db:q} {params.faa:q} > {log:q} 2>&1
                else
                    : > {output:q}.tmp
                    : > {log:q}
                fi
                mv {output:q}.tmp {output:q}
                """

        rule pg_annotate_pfam:
            input: expand(PG_PFAM_CHUNK_TABLE, chunk=PG_CHUNKS)
            output: PG_SOURCE_FILES["pfam"]
            log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_pfam_concat.log"
            params: tables=expand(PG_PFAM_CHUNK_TABLE, chunk=PG_CHUNKS), script=f"{PACKAGE_DIR}/workflow/scripts/pg_concat_tblout.py"
            localrule: True
            threads: 1
            resources: mem_mb=lambda wildcards: cap_mem_mb(256), runtime=lambda wildcards: cap_runtime(5)
            conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
            shell:
                """
                mkdir -p $(dirname {output:q}) $(dirname {log:q})
                ${{CONDA_PREFIX}}/bin/python {params.script:q} --out {output:q} {params.tables:q} > {log:q} 2>&1
                """

    if "cazy" in PG_ANNOTATE:
        rule pg_annotate_cazy:
            input: PG_REPS
            output: PG_SOURCE_FILES["cazy"]
            log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_cazy.log"
            params: db=PG_CAZY_DB, faa=PG_REPS, out=f"{PG_ANNOTATING}/cazy"
            threads: 4
            resources:
                mem_mb=lambda wildcards, attempt: cap_mem_mb(2048 * 2 ** (attempt - 1)),
                runtime=lambda wildcards, attempt: cap_runtime(30 * 2 ** (attempt - 1))
            conda: f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
            shell:
                """
                mkdir -p {params.out:q} $(dirname {log:q})
                tmp=$(mktemp -d {params.out:q}/.dbcan.XXXXXX)
                trap 'rm -rf "$tmp"' EXIT
                mkdir -p "$tmp/db"
                for suffix in "" .h3f .h3i .h3m .h3p; do
                    ln -sfn {params.db:q}"$suffix" "$tmp/db/dbCAN.hmm$suffix"
                done
                run_dbcan CAZyme_annotation --input_raw_data {params.faa:q} --mode protein --output_dir "$tmp" --db_dir "$tmp/db" --methods hmm --e_value_threshold_dbcan 1e-15 --coverage_threshold_dbcan 0.35 --threads {threads} > {log:q} 2>&1
                test -s "$tmp/dbCAN_hmm_results.tsv"
                mv "$tmp/dbCAN_hmm_results.tsv" {output:q}
                """

    rule pg_annotate_merge:
        input: faa=PG_REPS, sources=list(PG_SOURCE_FILES.values())
        output: table=f"{PG_ANNOTATING}/pg_reps_genes.tsv", qc=f"{PG_ANNOTATING}/pg_reps_genes.qc.json"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_merge.log"
        params:
            script=f"{PACKAGE_DIR}/workflow/scripts/merge_gene_annotations.py", faa=PG_REPS,
            options=" ".join(shlex.quote(value) for value in PG_MERGE_OPTIONS), sources=PG_SOURCES, thresholds=PG_THRESHOLDS
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, int(input.size_mb * 8)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 0.1)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
        shell:
            """
            mkdir -p $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.script:q} -faa {params.faa:q} --mag pg_reps {params.options} --sources {params.sources:q} {params.thresholds} --qc-output {output.qc:q}.tmp -o {output.table:q}.tmp > {log:q} 2>&1
            mv {output.table:q}.tmp {output.table:q}
            mv {output.qc:q}.tmp {output.qc:q}
            """

    rule pg_annotate_split:
        input: annotations=f"{PG_ANNOTATING}/pg_reps_genes.tsv", index=PG_INDEX, batches=pg_batches
        output:
            annotations=f"{OUTPUT_DIR}/profiling_pangenomes/final/family_annotations.tsv.xz",
            functions=f"{OUTPUT_DIR}/profiling_pangenomes/final/family_functions.tsv.xz",
            features=f"{OUTPUT_DIR}/profiling_pangenomes/final/feature_by_class.tsv"
        log: f"{OUTPUT_DIR}/profiling_pangenomes/logs/annotate_split.log"
        params:
            split=f"{PACKAGE_DIR}/workflow/scripts/pg_split_annotations.py", feature=f"{PACKAGE_DIR}/workflow/scripts/pg_feature_by_class.py",
            annotations=f"{PG_ANNOTATING}/pg_reps_genes.tsv", index=PG_INDEX,
            clusters=f"{OUTPUT_DIR}/profiling_pangenomes/clusters", sources=PG_SOURCES
        threads: 1
        resources:
            mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(2048, int(input.size_mb * 4)) * 2 ** (attempt - 1)),
            runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))
        conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
        shell:
            """
            mkdir -p $(dirname {output.annotations:q}) $(dirname {log:q})
            ${{CONDA_PREFIX}}/bin/python {params.split:q} --annotations {params.annotations:q} --index {params.index:q} --clusters-dir {params.clusters:q} --out-family-annotations {output.annotations:q}.tmp.xz --out-family-functions {output.functions:q}.tmp.xz --sources {params.sources:q} > {log:q} 2>&1
            ${{CONDA_PREFIX}}/bin/python {params.feature:q} --family-annotations {output.annotations:q}.tmp.xz --index {params.index:q} --out {output.features:q}.tmp >> {log:q} 2>&1
            mv {output.annotations:q}.tmp.xz {output.annotations:q}
            mv {output.functions:q}.tmp.xz {output.functions:q}
            mv {output.features:q}.tmp {output.features:q}
            """
