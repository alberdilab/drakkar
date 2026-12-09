import csv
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
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(4096, int(input.size_mb * 10)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 2)) * 2 ** (attempt - 1))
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
