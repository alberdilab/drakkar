####
# Config variables
####

import importlib.util
import shlex
from pathlib import Path

PACKAGE_DIR = config["package_dir"]
registry_path = Path(PACKAGE_DIR) / "database_registry.py"
registry_spec = importlib.util.spec_from_file_location("drakkar_database_registry", registry_path)
if registry_spec is None or registry_spec.loader is None:
    raise ImportError(f"Unable to load database registry from {registry_path}")

database_registry = importlib.util.module_from_spec(registry_spec)
registry_spec.loader.exec_module(database_registry)

# Software modules
GTDBTK_MODULE = config["GTDBTK_MODULE"]
PRODIGAL_MODULE = config["PRODIGAL_MODULE"]
HMMER_MODULE = config["HMMER_MODULE"]
MMSEQS2_MODULE = config["MMSEQS2_MODULE"]
SIGNALP_MODULE = config["SIGNALP_MODULE"]
GENOMAD_MODULE = config["GENOMAD_MODULE"]
FOLDSEEK_MODULE = config["FOLDSEEK_MODULE"]

# Annotation databases
KEGG_DB = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"]))
KEGG_DB_JSON = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"], ".json"))
KEGG_DB_KOLIST = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"], "_ko_list.tsv"))
CAZY_DB = str(database_registry.database_artifact_path("cazy", config["CAZY_DB"]))
PFAM_DB = str(database_registry.database_artifact_path("pfam", config["PFAM_DB"]))
PFAM_DB_EC = str(database_registry.database_artifact_path("pfam", config["PFAM_DB"], "_ec.tsv"))
NCBIFAM_DB = str(database_registry.database_artifact_path("ncbifam", config["NCBIFAM_DB"]))
NCBIFAM_RELEASE_DIR = database_registry.database_release_from_config(
    "ncbifam", config["NCBIFAM_DB"]
)
NCBIFAM_METADATA = str(NCBIFAM_RELEASE_DIR / "hmm_PGAP.tsv")
TIGRFAM_DB = str(database_registry.database_artifact_path("tigrfam", config["TIGRFAM_DB"]))
# Gene-level AMR uses AMRFinderPlus itself, not the NCBIfam-AMR HMM library that
# earlier releases searched with hmmscan. CARD/RGI is a second, independent
# caller over the same Prodigal proteins.
AMRFINDER_DB = config["AMRFINDER_DB"]
CARD_DB = config["CARD_DB"]
VFDB_DB = str(database_registry.database_artifact_path("vfdb", config["VFDB_DB"]))
VFDB_DB_TSV = str(database_registry.database_artifact_path("vfdb", config["VFDB_DB"], ".tsv"))
GENOMAD_DB = config["GENOMAD_DB"]
DBCAN_DB = config["DBCAN_DB"]
ANTISMASH_DB = config["ANTISMASH_DB"]
DEFENSEFINDER_DB = config["DEFENSEFINDER_DB"]
FOLDSEEK_DB = config["FOLDSEEK_DB"]
PROSTT5_MODEL = config["PROSTT5_MODEL"]
FOLDSEEK_MAP_DB = config["FOLDSEEK_MAP_DB"]
ANNOTATION_EVALUE = float(config.get("annotation_evalue", config.get("ANNOTATION_EVALUE", 1e-10)))
ANNOTATION_IDENTITY = float(config.get("annotation_identity", config.get("ANNOTATION_IDENTITY", 50.0)))
ANNOTATION_QUERY_COVERAGE = float(config.get(
    "annotation_query_coverage", config.get("ANNOTATION_QUERY_COVERAGE", 0.5)
))
ANNOTATION_TARGET_COVERAGE = float(config.get(
    "annotation_target_coverage", config.get("ANNOTATION_TARGET_COVERAGE", 0.5)
))

ANNOTATING_TYPE_SET = set(ANNOTATING_TYPE)

RUN_KEGG = "kegg" in ANNOTATING_TYPE_SET
RUN_CAZY = "cazy" in ANNOTATING_TYPE_SET
RUN_PFAM = "pfam" in ANNOTATING_TYPE_SET
RUN_NCBIFAM = "ncbifam" in ANNOTATING_TYPE_SET
RUN_TIGRFAM = "tigrfam" in ANNOTATING_TYPE_SET
RUN_VIRULENCE = "virulence" in ANNOTATING_TYPE_SET
RUN_AMR = "amr" in ANNOTATING_TYPE_SET
RUN_CARD = "card" in ANNOTATING_TYPE_SET
RUN_SIGNALP = "signalp" in ANNOTATING_TYPE_SET
RUN_DBCAN = "dbcan" in ANNOTATING_TYPE_SET
RUN_ANTISMASH = "antismash" in ANNOTATING_TYPE_SET
RUN_DEFENSE = "defense" in ANNOTATING_TYPE_SET
RUN_MOBILE = "mobile" in ANNOTATING_TYPE_SET
# Internal work in progress; the 2.0 CLI rejects structure/Foldseek requests.
RUN_STRUCTURE = "structure" in ANNOTATING_TYPE_SET

ENABLED_GENE_SOURCES = [
    source for source, enabled in (
        ("kegg", RUN_KEGG),
        ("cazy", RUN_CAZY),
        ("pfam", RUN_PFAM),
        ("ncbifam", RUN_NCBIFAM),
        ("tigrfam", RUN_TIGRFAM),
        ("virulence", RUN_VIRULENCE),
        ("amr", RUN_AMR),
        ("card", RUN_CARD),
        ("signalp", RUN_SIGNALP),
        ("defense", RUN_DEFENSE),
        ("structure", RUN_STRUCTURE),
    )
    if enabled
]

ENABLED_CLUSTER_SOURCES = [
    source for source, enabled in (
        ("dbcan", RUN_DBCAN),
        ("mobile", RUN_MOBILE),
        ("antismash", RUN_ANTISMASH),
        ("defense", RUN_DEFENSE),
    )
    if enabled
]

REPORT_SOURCE_NAMES = {
    "virulence": "vfdb",
    "amr": "ncbi_amrfinder",
    "card": "card",
    "defense": "defensefinder",
    "mobile": "genomad",
    "structure": "uniprot_swissprot",
}
ENABLED_REPORT_SOURCES = sorted({
    REPORT_SOURCE_NAMES.get(source, source)
    for source in ENABLED_GENE_SOURCES + ENABLED_CLUSTER_SOURCES
})

ANNOTATION_DATABASES = {}
if RUN_KEGG:
    ANNOTATION_DATABASES["kegg"] = config["KEGG_DB"]
if RUN_CAZY:
    ANNOTATION_DATABASES["cazy"] = config["CAZY_DB"]
if RUN_PFAM:
    ANNOTATION_DATABASES["pfam"] = config["PFAM_DB"]
if RUN_NCBIFAM:
    ANNOTATION_DATABASES["ncbifam"] = config["NCBIFAM_DB"]
if RUN_TIGRFAM:
    ANNOTATION_DATABASES["tigrfam"] = config["TIGRFAM_DB"]
if RUN_VIRULENCE:
    ANNOTATION_DATABASES["vfdb"] = config["VFDB_DB"]
if RUN_AMR:
    ANNOTATION_DATABASES["amrfinderplus"] = AMRFINDER_DB
if RUN_CARD:
    ANNOTATION_DATABASES["card"] = CARD_DB
if RUN_DBCAN:
    ANNOTATION_DATABASES["dbcan"] = DBCAN_DB
if RUN_ANTISMASH:
    ANNOTATION_DATABASES["antismash"] = ANTISMASH_DB
if RUN_DEFENSE:
    ANNOTATION_DATABASES["defensefinder"] = DEFENSEFINDER_DB
if RUN_MOBILE:
    ANNOTATION_DATABASES["genomad"] = GENOMAD_DB
if RUN_STRUCTURE:
    ANNOTATION_DATABASES["foldseek"] = FOLDSEEK_DB

ANNOTATION_TOOLS = {}
if RUN_KEGG or RUN_PFAM or RUN_NCBIFAM or RUN_TIGRFAM:
    ANNOTATION_TOOLS["hmmer"] = HMMER_MODULE
if RUN_AMR:
    ANNOTATION_TOOLS["amrfinderplus"] = "workflow/envs/amr_amrfinder.yaml"
if RUN_CARD:
    ANNOTATION_TOOLS["rgi"] = "workflow/envs/amr_rgi.yaml"
if RUN_VIRULENCE:
    ANNOTATION_TOOLS["mmseqs2"] = MMSEQS2_MODULE
if RUN_SIGNALP:
    ANNOTATION_TOOLS["signalp"] = SIGNALP_MODULE
if RUN_MOBILE:
    ANNOTATION_TOOLS["genomad"] = GENOMAD_MODULE
if RUN_STRUCTURE:
    ANNOTATION_TOOLS["foldseek"] = FOLDSEEK_MODULE

ANNOTATION_ENVIRONMENTS = {
    "functional": f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml",
}
if RUN_CAZY or RUN_DBCAN:
    ANNOTATION_ENVIRONMENTS["dbcan"] = (
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    )
if RUN_AMR:
    ANNOTATION_ENVIRONMENTS["amrfinder"] = (
        f"{PACKAGE_DIR}/workflow/envs/amr_amrfinder.yaml"
    )
if RUN_CARD:
    ANNOTATION_ENVIRONMENTS["rgi"] = f"{PACKAGE_DIR}/workflow/envs/amr_rgi.yaml"


def assignment_args(values):
    return " ".join(shlex.quote(f"{key}={value}") for key, value in values.items())


def selected_gene_annotation_inputs(wildcards):
    selected = []
    if RUN_KEGG:
        selected.append(f"{OUTPUT_DIR}/annotating/kegg/{wildcards.mag}.tsv")
    if RUN_CAZY:
        selected.append(f"{OUTPUT_DIR}/annotating/cazy/{wildcards.mag}/dbCAN_hmm_results.tsv")
    if RUN_PFAM:
        selected.append(f"{OUTPUT_DIR}/annotating/pfam/{wildcards.mag}.tsv")
    if RUN_NCBIFAM:
        selected.append(f"{OUTPUT_DIR}/annotating/ncbifam/{wildcards.mag}.tblout")
    if RUN_TIGRFAM:
        selected.append(f"{OUTPUT_DIR}/annotating/tigrfam/{wildcards.mag}.tblout")
    if RUN_VIRULENCE:
        selected.append(f"{OUTPUT_DIR}/annotating/vfdb/{wildcards.mag}.txt")
    if RUN_AMR:
        selected.append(f"{OUTPUT_DIR}/annotating/amr/{wildcards.mag}.tsv")
    if RUN_CARD:
        selected.append(f"{OUTPUT_DIR}/annotating/card/{wildcards.mag}.txt")
    if RUN_SIGNALP:
        selected.append(f"{OUTPUT_DIR}/annotating/signalp/{wildcards.mag}.txt")
    if RUN_DEFENSE:
        selected.append(f"{OUTPUT_DIR}/annotating/defensefinder/{wildcards.mag}/{wildcards.mag}_defense_finder_genes.tsv")
    if RUN_STRUCTURE:
        selected.append(f"{OUTPUT_DIR}/annotating/foldseek/{wildcards.mag}.tsv")
    return selected


def structure_gating_inputs(wildcards):
    # Genes annotated by these sequence tools are excluded from the structural
    # search. Only the enabled subset is used to define "unannotated".
    gating = []
    if RUN_KEGG:
        gating.append(f"{OUTPUT_DIR}/annotating/kegg/{wildcards.mag}.tsv")
    if RUN_PFAM:
        gating.append(f"{OUTPUT_DIR}/annotating/pfam/{wildcards.mag}.tsv")
    if RUN_CAZY:
        gating.append(f"{OUTPUT_DIR}/annotating/cazy/{wildcards.mag}/dbCAN_hmm_results.tsv")
    if RUN_NCBIFAM:
        gating.append(f"{OUTPUT_DIR}/annotating/ncbifam/{wildcards.mag}.tblout")
    if RUN_TIGRFAM:
        gating.append(f"{OUTPUT_DIR}/annotating/tigrfam/{wildcards.mag}.tblout")
    return gating


def selected_cluster_annotation_inputs(wildcards):
    selected = []
    if RUN_DBCAN:
        selected.append(f"{OUTPUT_DIR}/annotating/dbcan/{wildcards.mag}.tsv")
    if RUN_MOBILE:
        selected.append(f"{OUTPUT_DIR}/annotating/genomad/{wildcards.mag}.tsv")
    if RUN_ANTISMASH:
        selected.append(f"{OUTPUT_DIR}/annotating/antismash/{wildcards.mag}.tsv")
    if RUN_DEFENSE:
        selected.append(f"{OUTPUT_DIR}/annotating/defensefinder/{wildcards.mag}/{wildcards.mag}_defense_finder_systems.tsv")
    return selected

####
# Workflow rules
####

rule prodigal:
    input:
        lambda wildcards: MAGS_TO_FILES[wildcards.mag]
    output:
        nt=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.fna",
        aa=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa",
        gff=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.gff"
    params:
        prodigal_module={PRODIGAL_MODULE}
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    threads: 1
    message: "Predicting genes of MAG {wildcards.mag}..."
    shell:
        """
        module purge
        module load {params.prodigal_module}
        if [[ "{input}" == *.gz ]]; then
            gzip -dc {input} | prodigal -d {output.nt} -a {output.aa} -o {output.gff} -f gff
        else
            prodigal -i {input} -d {output.nt} -a {output.aa} -o {output.gff} -f gff
        fi
        """

rule kegg:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        txt=f"{OUTPUT_DIR}/annotating/kegg/{{mag}}.txt",
        tsv=f"{OUTPUT_DIR}/annotating/kegg/{{mag}}.tsv"
    params:
        hmmer_module={HMMER_MODULE},
        db={KEGG_DB},
        scratch=f"{PACKAGE_DIR}/workflow/scripts/local_scratch.sh"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 60)) * 2 ** (attempt - 1))
    threads: 1
    message: "Annotating KEGG orthologs of MAG {wildcards.mag}..."
    shell:
        """
        module purge
        module load {params.hmmer_module}
        # KOfam acceptance is based on the per-model score cutoffs in ko_list.
        # Keep HMMER's permissive reporting boundary here so a hit is not lost
        # before merge_gene_annotations.py can apply its model-specific cutoff.
        # Search a node-local copy of the pressed library, not the NFS one.
        source {params.scratch}
        drakkar_scratch_init
        db=$(drakkar_stage_hmm {params.db})
        hmmscan -o {output.txt} --tblout {output.tsv} -E 10 --domE 10 --noali "$db" {input}
        """

rule select_kegg:
    input:
        expand(f"{OUTPUT_DIR}/annotating/kegg/{{mag}}.tsv",mag=mags)
    output:
        tsv=f"{OUTPUT_DIR}/annotating/kegg/kegg.tsv",
        csv=f"{OUTPUT_DIR}/annotating/kegg/kegg.csv"
    params:
        package_dir={PACKAGE_DIR}
    threads: 1
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(1*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, attempt: cap_runtime(10 * 2 ** (attempt - 1))
    message: "Selecting and merging all KOs of MAG {wildcards.mag}..."
    shell:
        """
        cat {input} > {output.tsv}
        python {params.package_dir}/workflow/scripts/select_ko.py {output.tsv} {output.csv}
        """

rule cazy:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        f"{OUTPUT_DIR}/annotating/cazy/{{mag}}/dbCAN_hmm_results.tsv"
    params:
        db={CAZY_DB},
        db_dir=f"{OUTPUT_DIR}/annotating/cazy/{{mag}}/db",
        output_dir=f"{OUTPUT_DIR}/annotating/cazy/{{mag}}",
        evalue=1e-15,
        coverage=0.35
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    message: "Annotating CAZymes of MAG {wildcards.mag} with dbCAN..."
    shell:
        """
        set -euo pipefail
        mkdir -p "{params.db_dir}"
        ln -sfn "{params.db}" "{params.db_dir}/dbCAN.hmm"
        run_dbcan CAZyme_annotation \
            --input_raw_data {input} \
            --mode protein \
            --output_dir {params.output_dir} \
            --db_dir {params.db_dir} \
            --methods hmm \
            --e_value_threshold_dbcan {params.evalue} \
            --coverage_threshold_dbcan {params.coverage} \
            --threads {threads}
        if [ ! -s "{output}" ]; then
            echo "ERROR: dbCAN did not produce a non-empty coverage-filtered HMM result: {output}" >&2
            exit 1
        fi
        """

rule pfam:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        txt=f"{OUTPUT_DIR}/annotating/pfam/{{mag}}.txt",
        tsv=f"{OUTPUT_DIR}/annotating/pfam/{{mag}}.tsv"
    params:
        hmmer_module={HMMER_MODULE},
        db={PFAM_DB},
        scratch=f"{PACKAGE_DIR}/workflow/scripts/local_scratch.sh"
    threads:
        1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 30)) * 2 ** (attempt - 1))
    message: "Annotating PFAMs of MAG {wildcards.mag}..."
    shell:
        """
        module purge
        module load {params.hmmer_module}
        source {params.scratch}
        drakkar_scratch_init
        db=$(drakkar_stage_hmm {params.db})
        hmmscan -o {output.txt} --tblout {output.tsv} --cut_ga --noali "$db" {input}
        """

rule ncbifam:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        f"{OUTPUT_DIR}/annotating/ncbifam/{{mag}}.tblout"
    params:
        hmmer_module={HMMER_MODULE},
        db={NCBIFAM_DB},
        scratch=f"{PACKAGE_DIR}/workflow/scripts/local_scratch.sh"
    threads:
        1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(16*1024, int(input.size_mb * 1024 * 8)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 120)) * 2 ** (attempt - 1))
    message: "Annotating NCBIfam families of MAG {wildcards.mag}..."
    shell:
        """
        set -euo pipefail
        module purge
        module load {params.hmmer_module}
        # --domtblout retains model/query coordinates and domain scores. Every
        # accepted sequence and domain must clear its model's native TC1/TC2.
        # A profile without TC values makes HMMER fail; there is deliberately
        # no generic E-value fallback.
        source {params.scratch}
        drakkar_scratch_init
        db=$(drakkar_stage_hmm {params.db:q})
        hmmscan \
            -o /dev/null \
            --domtblout {output:q} \
            --cut_tc \
            --noali \
            "$db" \
            {input:q}
        """

rule tigrfam:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        f"{OUTPUT_DIR}/annotating/tigrfam/{{mag}}.tblout"
    params:
        hmmer_module={HMMER_MODULE},
        db={TIGRFAM_DB},
        scratch=f"{PACKAGE_DIR}/workflow/scripts/local_scratch.sh"
    threads:
        1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(16*1024, int(input.size_mb * 1024 * 8)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 120)) * 2 ** (attempt - 1))
    message: "Annotating legacy TIGRFAM families of MAG {wildcards.mag}..."
    shell:
        """
        set -euo pipefail
        module purge
        module load {params.hmmer_module}
        # Legacy TIGRFAM and versioned NCBIfam are separate identifier
        # namespaces. Search the complete legacy library with its native TC1/TC2
        # cutoffs and retain every accepted profile/gene pair for projection.
        source {params.scratch}
        drakkar_scratch_init
        db=$(drakkar_stage_hmm {params.db:q})
        hmmscan \
            -o /dev/null \
            --domtblout {output:q} \
            --cut_tc \
            --noali \
            "$db" \
            {input:q}
        """

rule vfdb:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        f"{OUTPUT_DIR}/annotating/vfdb/{{mag}}.txt"
    params:
        mmseqs2_module={MMSEQS2_MODULE},
        db={VFDB_DB},
        scratch=f"{PACKAGE_DIR}/workflow/scripts/local_scratch.sh"
    threads:
        1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    message: "Annotating virulence factors of MAG {wildcards.mag}..."
    shell:
        """
        module purge
        module load {params.mmseqs2_module}
        source {params.scratch}
        drakkar_scratch_init
        db=$(drakkar_stage_mmseqs_db {params.db})
        mkdir "$DRAKKAR_SCRATCH_DIR/tmp"
        mmseqs easy-search {input} "$db" {output} "$DRAKKAR_SCRATCH_DIR/tmp" --remove-tmp-files 1 \
            --format-output query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qcov,tcov
        """

rule amr_gff:
    input:
        gff=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.gff",
        faa=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        f"{OUTPUT_DIR}/annotating/amr/{{mag}}.amrfinder.gff"
    params:
        package_dir={PACKAGE_DIR}
    threads:
        1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(5, int(input.size_mb * 2)) * 2 ** (attempt - 1))
    message: "Preparing the AMRFinderPlus GFF of MAG {wildcards.mag}..."
    shell:
        """
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        $PYTHON_BIN {params.package_dir}/workflow/scripts/prepare_amrfinder_gff.py \
            {input.gff:q} \
            {output:q} \
            --proteins {input.faa:q}
        """

rule amr:
    input:
        contigs=lambda wildcards: MAGS_TO_FILES[wildcards.mag],
        faa=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa",
        gff=f"{OUTPUT_DIR}/annotating/amr/{{mag}}.amrfinder.gff"
    output:
        f"{OUTPUT_DIR}/annotating/amr/{{mag}}.tsv"
    params:
        db={AMRFINDER_DB},
        contigs=f"{OUTPUT_DIR}/annotating/amr/{{mag}}.contigs.fna"
    threads:
        4
    conda:
        f"{PACKAGE_DIR}/workflow/envs/amr_amrfinder.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(4*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 20)) * 2 ** (attempt - 1))
    message: "Annotating AMR genes of MAG {wildcards.mag} with AMRFinderPlus..."
    shell:
        r"""
        set -euo pipefail
        # Combined mode needs the contigs uncompressed alongside the proteins
        # and the GFF. --organism is deliberately omitted: its vocabulary is a
        # short list of clinical taxa, so point mutations are out of scope here
        # and stay with the dedicated `drakkar amr` workflow.
        case {input.contigs:q} in
            *.gz) gzip -dc {input.contigs:q} > {params.contigs:q} ;;
            *) cp {input.contigs:q} {params.contigs:q} ;;
        esac
        amrfinder \
            --nucleotide {params.contigs:q} \
            --protein {input.faa:q} \
            --gff {input.gff:q} \
            --annotation_format standard \
            --database {params.db:q} \
            --threads {threads} \
            --print_node \
            --name {wildcards.mag:q} \
            --output {output:q}
        rm -f {params.contigs:q}
        test -s {output:q}
        """

rule card:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        txt=f"{OUTPUT_DIR}/annotating/card/{{mag}}.txt",
        json=f"{OUTPUT_DIR}/annotating/card/{{mag}}.json"
    params:
        card_root={CARD_DB},
        output_base=lambda wildcards: str(
            Path(f"{OUTPUT_DIR}/annotating/card/{wildcards.mag}").resolve()
        ),
        proteins=lambda wildcards, input: str(Path(input[0]).resolve())
    threads:
        8
    conda:
        f"{PACKAGE_DIR}/workflow/envs/amr_rgi.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 20)) * 2 ** (attempt - 1))
    message: "Annotating CARD determinants of MAG {wildcards.mag} with RGI..."
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.txt:q})
        # Protein mode keeps RGI on the same Prodigal calls as every other gene
        # source, so ORF_ID joins straight to the gene table. Contig mode would
        # make RGI call its own ORFs, which would not match. --local requires
        # CARD's localDB in the working directory.
        cd {params.card_root:q}
        rgi main \
            --input_sequence {params.proteins:q} \
            --output_file {params.output_base:q} \
            --input_type protein \
            --alignment_tool DIAMOND \
            --threads {threads} \
            --local \
            --clean
        # The outputs are checked by absolute path: this shell has cd'ed into
        # the CARD root, so the rule-relative output paths no longer resolve.
        test -s {params.output_base:q}.txt
        test -s {params.output_base:q}.json
        """

rule signalp:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        f"{OUTPUT_DIR}/annotating/signalp/{{mag}}.txt"
    params:
        signalp_module={SIGNALP_MODULE},
        tmp=f"{OUTPUT_DIR}/annotating/signalp/{{mag}}"
    threads:
        8
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 100)) * 2 ** (attempt - 1))
    shell:
        """
        module purge
        module load {params.signalp_module}
        signalp6 --fastafile {input} --output_dir {params.tmp} --write_procs {threads}
        cat {params.tmp}/output.gff3 | cut -f1,3,6 | awk -F' # |[ \t]+' '!/^#/ {{print $1, $6, $7}}' OFS='\t' > {output}
        """

rule foldseek_orphans:
    input:
        faa=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa",
        gating=structure_gating_inputs
    output:
        f"{OUTPUT_DIR}/annotating/foldseek/{{mag}}_orphans.faa"
    params:
        package_dir={PACKAGE_DIR},
        evalue={ANNOTATION_EVALUE}
    threads:
        1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    message: "Selecting genes of MAG {wildcards.mag} without a sequence-homology annotation..."
    shell:
        """
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        $PYTHON_BIN {params.package_dir}/workflow/scripts/extract_unannotated_genes.py \
            -faa {input.faa} \
            -annotations {input.gating} \
            -evalue {params.evalue} \
            -o {output}
        """

rule foldseek:
    input:
        f"{OUTPUT_DIR}/annotating/foldseek/{{mag}}_orphans.faa"
    output:
        f"{OUTPUT_DIR}/annotating/foldseek/{{mag}}.tsv"
    params:
        foldseek_module={FOLDSEEK_MODULE},
        db={FOLDSEEK_DB},
        prostt5={PROSTT5_MODEL},
        tmp=f"{OUTPUT_DIR}/annotating/foldseek/{{mag}}_tmp"
    threads:
        8
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(16*1024, int(input.size_mb * 1024 * 8)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 120)) * 2 ** (attempt - 1))
    message: "Structurally annotating orphan genes of MAG {wildcards.mag} with Foldseek/ProstT5..."
    shell:
        """
        if [ ! -s {input} ]; then
            echo "No unannotated genes for {wildcards.mag}, skipping Foldseek..."
            touch {output}
        else
            module purge
            module load {params.foldseek_module}
            foldseek easy-search {input} {params.db} {output} {params.tmp} \
                --prostt5-model {params.prostt5} \
                --gpu 0 \
                --threads {threads} \
                --format-output query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits
            rm -rf {params.tmp}
        fi
        """

rule merge_gene_annotations:
    input:
        gff=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.gff",
        selected=selected_gene_annotation_inputs
    output:
        table=f"{OUTPUT_DIR}/annotating/final/{{mag}}_genes.tsv",
        qc=f"{OUTPUT_DIR}/annotating/final/{{mag}}_genes.qc.json"
    params:
        package_dir={PACKAGE_DIR},
        mag=lambda wildcards: wildcards.mag,
        kegg_db={KEGG_DB_JSON},
        kegg_cutoffs={KEGG_DB_KOLIST},
        ec_db={PFAM_DB_EC},
        ncbifam_metadata={NCBIFAM_METADATA},
        tigrfam_db={TIGRFAM_DB},
        vf_db={VFDB_DB_TSV},
        foldseek_db={FOLDSEEK_MAP_DB},
        sources=",".join(ENABLED_GENE_SOURCES),
        evalue={ANNOTATION_EVALUE},
        identity={ANNOTATION_IDENTITY},
        query_coverage={ANNOTATION_QUERY_COVERAGE},
        target_coverage={ANNOTATION_TARGET_COVERAGE},
        kegg=lambda wildcards: f"{OUTPUT_DIR}/annotating/kegg/{wildcards.mag}.tsv",
        pfam=lambda wildcards: f"{OUTPUT_DIR}/annotating/pfam/{wildcards.mag}.tsv",
        ncbifam=lambda wildcards: f"{OUTPUT_DIR}/annotating/ncbifam/{wildcards.mag}.tblout",
        tigrfam=lambda wildcards: f"{OUTPUT_DIR}/annotating/tigrfam/{wildcards.mag}.tblout",
        cazy=lambda wildcards: f"{OUTPUT_DIR}/annotating/cazy/{wildcards.mag}/dbCAN_hmm_results.tsv",
        vf=lambda wildcards: f"{OUTPUT_DIR}/annotating/vfdb/{wildcards.mag}.txt",
        amr=lambda wildcards: f"{OUTPUT_DIR}/annotating/amr/{wildcards.mag}.tsv",
        card=lambda wildcards: f"{OUTPUT_DIR}/annotating/card/{wildcards.mag}.txt",
        signalp=lambda wildcards: f"{OUTPUT_DIR}/annotating/signalp/{wildcards.mag}.txt",
        defense=lambda wildcards: f"{OUTPUT_DIR}/annotating/defensefinder/{wildcards.mag}/{wildcards.mag}_defense_finder_genes.tsv",
        foldseek=lambda wildcards: f"{OUTPUT_DIR}/annotating/foldseek/{wildcards.mag}.tsv"
    threads:
        1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 50)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    message: "Merging gene annotations of MAG {wildcards.mag}..."
    shell:
        """
        # Set python path to conda environment to avoid conflicts with modules
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        echo "INFO Using python from $PYTHON_BIN"
        $PYTHON_BIN {params.package_dir}/workflow/scripts/merge_gene_annotations.py \
            -gff {input.gff} \
            --mag {params.mag} \
            -kegg {params.kegg} \
            -keggdb {params.kegg_db} \
            -keggcutoffs {params.kegg_cutoffs} \
            -pfam {params.pfam} \
            -ec {params.ec_db} \
            -ncbifam {params.ncbifam} \
            -ncbifam-metadata {params.ncbifam_metadata} \
            -tigrfam {params.tigrfam} \
            -tigrfam-db {params.tigrfam_db} \
            -cazy {params.cazy} \
            -vf {params.vf} \
            -vfdb {params.vf_db} \
            -amr {params.amr} \
            -card {params.card} \
            -signalp {params.signalp} \
            -defense {params.defense} \
            -foldseek {params.foldseek} \
            -foldseekdb {params.foldseek_db} \
            --sources {params.sources} \
            --evalue {params.evalue} \
            --identity {params.identity} \
            --query-coverage {params.query_coverage} \
            --target-coverage {params.target_coverage} \
            --qc-output {output.qc} \
            -o {output.table}
        """

rule dbcan:
    input:
        lambda wildcards: MAGS_TO_FILES[wildcards.mag]
    output:
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/uniInput.gff",
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/dbCAN_hmm_results.tsv"
    threads:
        1
    params:
        package_dir={PACKAGE_DIR},
        output_dir=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}",
        db={DBCAN_DB}
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 5)) * 2 ** (attempt - 1))
    shell:
        """
        run_dbcan CAZyme_annotation \
            --input_raw_data {input} \
            --mode prok \
            --output_dir {params.output_dir} \
            --db_dir {params.db} \
            --methods hmm \
            --threads {threads}
        """

rule dbcan2:
    input:
        gff=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/uniInput.gff",
        tsv=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/dbCAN_hmm_results.tsv"
    output:
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/total_cgc_info.tsv"
    threads:
        1
    params:
        package_dir={PACKAGE_DIR},
        output_dir=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}",
        db={DBCAN_DB}
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    shell:
        """
        run_dbcan gff_process \
            --input_gff {input.gff} \
            --output_dir {params.output_dir} \
            --db_dir {params.db} \
            --gff_type prodigal \
            --threads {threads}
    
        python {params.package_dir}/workflow/scripts/update_cgc_cazy_annotations.py \
            --hmm_results {input.tsv} \
            --gff {params.output_dir}/cgc.gff
        """
    
rule dbcan3:
    input:
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/total_cgc_info.tsv"
    output:
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/cgc_standard_out.tsv"
    threads:
        1
    params:
        package_dir={PACKAGE_DIR},
        output_dir=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}"
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 15)) * 2 ** (attempt - 1))
    shell:
        """
        run_dbcan cgc_finder --output_dir {params.output_dir}
        """

rule dbcan4:
    input:
        fasta=lambda wildcards: MAGS_TO_FILES[wildcards.mag],
        cgc=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/cgc_standard_out.tsv"
    output:
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/substrate_prediction.tsv"
    threads:
        1
    params:
        package_dir={PACKAGE_DIR},
        output_dir=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}",
        db={DBCAN_DB}
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 5)) * 2 ** (attempt - 1))
    shell:
        """
        run_dbcan substrate_prediction \
            --input_raw_data {input.fasta} \
            --mode prok \
            --output_dir {params.output_dir} \
            --db_dir {params.db}
        """

rule dbcan_summary:
    input:
        cgc=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/cgc_standard_out.tsv",
        substrate=f"{OUTPUT_DIR}/annotating/dbcan/{{mag}}/substrate_prediction.tsv"
    output:
        f"{OUTPUT_DIR}/annotating/dbcan/{{mag,[^/]+}}.tsv"  #wildcard modified to avoid recursive loops
    threads:
        1
    params:
        package_dir={PACKAGE_DIR}
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function_dbcan.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    shell:
        """
        python {params.package_dir}/workflow/scripts/dbcan_region.py \
            -i {input.cgc} \
            -p {input.substrate} \
            -o {output}
        """

rule antismash:
    input:
        fna=lambda wildcards: MAGS_TO_FILES[wildcards.mag],
        gff=f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.gff"
    output:
        f"{OUTPUT_DIR}/annotating/antismash/{{mag}}/regions.js"
    params:
        db={ANTISMASH_DB},
        out_dir=f"{OUTPUT_DIR}/annotating/antismash/{{mag}}",
    threads:
        1
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    shell:
        """
        rm -rf {params.out_dir:q}
        antismash  \
            --databases {params.db} \
            --output-dir {params.out_dir} \
            --genefinding-gff3 {input.gff} \
            -c {threads} \
            {input.fna}
        """

rule antismash_regions:
    input:
        f"{OUTPUT_DIR}/annotating/antismash/{{mag}}/regions.js"
    output:
        summary=f"{OUTPUT_DIR}/annotating/antismash/{{mag,[^/]+}}.tsv",
        genes=f"{OUTPUT_DIR}/annotating/antismash/{{mag}}_genes.tsv"
    threads:
        1
    params:
        package_dir={PACKAGE_DIR}
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 5)) * 2 ** (attempt - 1))
    shell:
        """
        python {params.package_dir}/workflow/scripts/antismash_regions.py \
            -i {input} \
            -s {output.summary} \
            -g {output.genes}
        """

rule defensefinder:
    input:
        f"{OUTPUT_DIR}/annotating/prodigal/{{mag}}.faa"
    output:
        genes=f"{OUTPUT_DIR}/annotating/defensefinder/{{mag}}/{{mag}}_defense_finder_genes.tsv",
        systems=f"{OUTPUT_DIR}/annotating/defensefinder/{{mag}}/{{mag}}_defense_finder_systems.tsv"
    threads:
        1
    params:
        package_dir={PACKAGE_DIR},
        out_dir=f"{OUTPUT_DIR}/annotating/defensefinder/{{mag}}",
        db={DEFENSEFINDER_DB}
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(1024, int(input.size_mb * 1024 * 4)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 15)) * 2 ** (attempt - 1))
    shell:
        """
        defense-finder run \
            -w {threads} \
            -o {params.out_dir} \
            --models-dir {params.db} \
            --skip-model-version-check \
            -a \
            {input}
        """

rule genomad:
    input:
        lambda wildcards: MAGS_TO_FILES[wildcards.mag]
    output:
        summary=f"{OUTPUT_DIR}/annotating/genomad/{{mag}}/{{mag}}_summary/{{mag}}_virus_summary.tsv",
        genes=f"{OUTPUT_DIR}/annotating/genomad/{{mag}}/{{mag}}_summary/{{mag}}_virus_genes.tsv"
    params:
        genomad_module={GENOMAD_MODULE},
        outdir=f"{OUTPUT_DIR}/annotating/genomad/{{mag}}",
        db={GENOMAD_DB}
    threads:
        1
    # Sized for single MAGs, a few MB on one thread, where geNomad's fixed
    # start-up cost dominates. Whole assemblies are a very different regime --
    # see rule genomad_amr_context in amr.smk.
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(16*1024, int(input.size_mb * 50)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 20)) * 2 ** (attempt - 1))
    shell:
        """
        module purge
        module load {params.genomad_module}
        # Prevent the drakkar conda env (and ~/.local) from shadowing the
        # genomad module's own Python packages, e.g. its pinned numpy <= 2.2.
        unset PYTHONPATH
        export PYTHONNOUSERSITE=1
        genomad end-to-end \
            -t {threads} \
            {input} \
            {params.outdir} \
            {params.db}
        """

rule genomad_regions:
    input:
        summary=f"{OUTPUT_DIR}/annotating/genomad/{{mag}}/{{mag}}_summary/{{mag}}_virus_summary.tsv",
        genes=f"{OUTPUT_DIR}/annotating/genomad/{{mag}}/{{mag}}_summary/{{mag}}_virus_genes.tsv"
    output:
        summary=f"{OUTPUT_DIR}/annotating/genomad/{{mag,[^/]+}}.tsv", #wildcard modified to avoid recursive loops
        genes=f"{OUTPUT_DIR}/annotating/genomad/{{mag}}_genes.tsv"
    params:
        package_dir={PACKAGE_DIR},
        min_marker=5,
        min_score=0.95
    threads:
        1
    localrule: True
    shell:
        """
        python {params.package_dir}/workflow/scripts/genomad_regions.py \
            -s {input.summary} \
            -g {input.genes} \
            -o {output.summary} \
            -G {output.genes} \
            --min-marker-enrichment {params.min_marker} \
            --min-virus-score {params.min_score}
        """

rule merge_cluster_annotations:
    input:
        selected=selected_cluster_annotation_inputs
    output:
        table=f"{OUTPUT_DIR}/annotating/final/{{mag}}_clusters.tsv",
        qc=f"{OUTPUT_DIR}/annotating/final/{{mag}}_clusters.qc.json"
    params:
        package_dir={PACKAGE_DIR},
        mag=lambda wildcards: wildcards.mag,
        sources=",".join(ENABLED_CLUSTER_SOURCES),
        dbcan=lambda wildcards: f"{OUTPUT_DIR}/annotating/dbcan/{wildcards.mag}.tsv",
        genomad=lambda wildcards: f"{OUTPUT_DIR}/annotating/genomad/{wildcards.mag}.tsv",
        antismash=lambda wildcards: f"{OUTPUT_DIR}/annotating/antismash/{wildcards.mag}.tsv",
        defense=lambda wildcards: f"{OUTPUT_DIR}/annotating/defensefinder/{wildcards.mag}/{wildcards.mag}_defense_finder_systems.tsv"
    threads:
        1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 50)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(10, int(input.size_mb * 10)) * 2 ** (attempt - 1))
    message: "Merging cluster annotations of MAG {wildcards.mag}..."
    shell:
        """
        # Set python path to conda environment to avoid conflicts with modules
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        echo "INFO Using python from $PYTHON_BIN"
        $PYTHON_BIN {params.package_dir}/workflow/scripts/merge_cluster_annotations.py \
            -dbcan {params.dbcan} \
            -genomad {params.genomad} \
            -antismash {params.antismash} \
            -defense {params.defense} \
            --mag {params.mag} \
            --sources {params.sources} \
            --qc-output {output.qc} \
            -o {output.table}
        """

rule final_gene_annotation_table:
    input:
        expand(f"{OUTPUT_DIR}/annotating/final/{{mag}}_genes.tsv",mag=mags)
    output:
        f"{OUTPUT_DIR}/annotating/gene_annotations.tsv.xz"
    threads:
        4
    # awk and xz stream the tables through a fixed amount of memory, so only
    # the runtime (bounded by xz throughput) scales with input size.
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(4*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb / 20)) * 2 ** (attempt - 1))
    message: "Generating final gene annotation file..."
    shell:
        """
        awk 'FNR==1 && NR!=1 {{ next }} {{ print }}' {input} | xz -T {threads} -c > {output}
        """

rule gifter_input:
    input:
        f"{OUTPUT_DIR}/annotating/gene_annotations.tsv.xz"
    output:
        f"{OUTPUT_DIR}/annotating/gifter_input.tsv.xz"
    params:
        package_dir={PACKAGE_DIR}
    threads:
        1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb / 20)) * 2 ** (attempt - 1))
    message: "Projecting generic gene-resolved evidence for gifter..."
    shell:
        """
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        $PYTHON_BIN {params.package_dir}/workflow/scripts/project_gifter_input.py \
            --input {input:q} \
            --output {output:q}
        """

rule final_cluster_annotation_table:
    input:
        expand(f"{OUTPUT_DIR}/annotating/final/{{mag}}_clusters.tsv",mag=mags)
    output:
        f"{OUTPUT_DIR}/annotating/cluster_annotations.tsv.xz"
    threads:
        4
    # awk and xz stream the tables through a fixed amount of memory, so only
    # the runtime (bounded by xz throughput) scales with input size.
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(4*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb / 20)) * 2 ** (attempt - 1))
    message: "Generating final cluster annotation file..."
    shell:
        """
        awk 'FNR==1 && NR!=1 {{ next }} {{ print }}' {input} | xz -T {threads} -c > {output}
        """


rule annotation_report:
    input:
        qc=[
            *(
                expand(f"{OUTPUT_DIR}/annotating/final/{{mag}}_genes.qc.json", mag=mags)
                if RUN_GENE_ANNOTATIONS else []
            ),
            *(
                expand(f"{OUTPUT_DIR}/annotating/final/{{mag}}_clusters.qc.json", mag=mags)
                if RUN_CLUSTER_ANNOTATIONS else []
            ),
        ],
        tables=[
            *(
                [f"{OUTPUT_DIR}/annotating/gene_annotations.tsv.xz"]
                if RUN_GENE_ANNOTATIONS else []
            ),
            *(
                [f"{OUTPUT_DIR}/annotating/cluster_annotations.tsv.xz"]
                if RUN_CLUSTER_ANNOTATIONS else []
            ),
            *(
                [f"{OUTPUT_DIR}/annotating/gifter_input.tsv.xz"]
                if RUN_GIFTER_INPUT else []
            ),
        ]
    output:
        manifest=f"{OUTPUT_DIR}/annotating/annotation_manifest.yaml",
        qc=f"{OUTPUT_DIR}/annotating/annotation_qc.tsv"
    params:
        package_dir={PACKAGE_DIR},
        sources=",".join(ENABLED_REPORT_SOURCES),
        thresholds=assignment_args({
            "annotation_evalue": ANNOTATION_EVALUE,
            "annotation_identity_percent": ANNOTATION_IDENTITY,
            "annotation_query_coverage": ANNOTATION_QUERY_COVERAGE,
            "annotation_target_coverage": ANNOTATION_TARGET_COVERAGE,
            "kofam_acceptance": "native_model_cutoffs",
            **({"ncbifam_acceptance": "native_trusted_cutoffs_no_fallback"} if RUN_NCBIFAM else {}),
            **({"tigrfam_acceptance": "native_trusted_cutoffs_no_fallback"} if RUN_TIGRFAM else {}),
        }),
        databases=assignment_args(ANNOTATION_DATABASES),
        tools=assignment_args(ANNOTATION_TOOLS),
        environments=assignment_args(ANNOTATION_ENVIRONMENTS),
        tables=assignment_args({
            **(
                {"gene_annotations": f"{OUTPUT_DIR}/annotating/gene_annotations.tsv.xz"}
                if RUN_GENE_ANNOTATIONS else {}
            ),
            **(
                {"cluster_annotations": f"{OUTPUT_DIR}/annotating/cluster_annotations.tsv.xz"}
                if RUN_CLUSTER_ANNOTATIONS else {}
            ),
            **(
                {"gifter_input": f"{OUTPUT_DIR}/annotating/gifter_input.tsv.xz"}
                if RUN_GIFTER_INPUT else {}
            ),
        })
    threads:
        1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(15 * 2 ** (attempt - 1))
    message: "Writing annotation provenance manifest and QC summary..."
    shell:
        """
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        $PYTHON_BIN {params.package_dir}/workflow/scripts/write_annotation_report.py \
            --qc-input {input.qc} \
            --manifest-output {output.manifest} \
            --qc-output {output.qc} \
            --enabled-sources {params.sources} \
            --threshold {params.thresholds} \
            --database {params.databases} \
            --tool {params.tools} \
            --environment {params.environments} \
            --table {params.tables}
        """
