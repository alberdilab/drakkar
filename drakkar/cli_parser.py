import argparse
import os
import math

from drakkar import __version__
from drakkar.cli_context import DEFAULT_CATALOGING_BINNERS
from drakkar.cli_help import RichArgumentParser, _set_help_metadata
from drakkar.cli_validation import (
    add_benchmark_argument,
    add_database_check_arguments,
    add_resource_multiplier_arguments,
    add_snakemake_override_arguments,
    nonnegative_float as _nonnegative_float,
    percent_float,
    percent_int,
    positive_unit_interval_float,
    positive_int,
    unit_interval_float,
    subsample_option,
)
from drakkar.database_latest import DEFAULT_TIMEOUT as DEFAULT_LATEST_TIMEOUT
from drakkar.database_registry import MANAGED_DATABASES


def nonnegative_float(value):
    result = _nonnegative_float(value)
    if not math.isfinite(result):
        raise argparse.ArgumentTypeError("must be a finite nonnegative number")
    return result


def add_annotation_filter_arguments(parser):
    parser.add_argument(
        "--annotation-evalue",
        dest="annotation_evalue",
        required=False,
        type=nonnegative_float,
        default=None,
        help="Maximum e-value for merged gene annotation hits. Default: config value, initially 1e-10.",
    )
    parser.add_argument(
        "--annotation-identity",
        dest="annotation_identity",
        required=False,
        type=percent_float,
        default=None,
        help="Minimum percent identity for merged gene annotation hits with identity values. Default: config value, initially 50.",
    )
    parser.add_argument(
        "--annotation-query-coverage",
        dest="annotation_query_coverage",
        required=False,
        type=unit_interval_float,
        default=None,
        help="Minimum VFDB/MMseqs query coverage as a fraction from 0 to 1. Default: config value, initially 0.5.",
    )
    parser.add_argument(
        "--annotation-target-coverage",
        dest="annotation_target_coverage",
        required=False,
        type=unit_interval_float,
        default=None,
        help="Minimum VFDB/MMseqs target coverage as a fraction from 0 to 1. Default: config value, initially 0.5.",
    )


def add_bin_filter_arguments(parser):
    parser.add_argument(
        "--min-completeness",
        dest="min_completeness",
        required=False,
        type=percent_int,
        default=None,
        help="Minimum completeness (%%) required for a bin to be kept by Binette. Default: config value, initially 70.",
    )
    parser.add_argument(
        "--max-contamination",
        dest="max_contamination",
        required=False,
        type=percent_int,
        default=None,
        help="Maximum contamination (%%) allowed for a bin to be kept by Binette. Default: config value, initially 10.",
    )
    parser.add_argument(
        "--min-bin-length",
        "--min-length",
        dest="min_bin_length",
        required=False,
        type=positive_int,
        default=None,
        help="Minimum bin length in bp required for a bin to be kept by Binette. Default: config value, initially 200000.",
    )
    parser.add_argument(
        "--max-bin-length",
        "--max-length",
        dest="max_bin_length",
        required=False,
        type=positive_int,
        default=None,
        help="Maximum bin length in bp allowed for a bin to be kept by Binette. Default: config value, initially 10000000.",
    )


PANGENOME_ANNOTATION_SOURCES = ("kegg", "pfam", "cazy")

PANGENOME_DEFAULTS = {
    "identity": 0.80, "coverage": 0.80, "cov_mode": 0, "sensitivity": 7.5,
    "core": 0.95, "softcore": 0.90, "shell": 0.15, "core_alpha": 0.05,
    "min_genomes": 5, "merge_fragments": True, "split_paralogs": True,
    "flag_contamination": True,
}


PANGENOME_PROFILE_DEFAULTS = {
    "profile": False, "nr_identity": 0.99, "min_read_identity": 0.95,
    "min_copy_number": 0.35, "min_core_depth": 3.0,
    "min_core_breadth": 0.5, "min_breadth": 0.25,
    "core_min_frequency": 0.95, "min_short_breadth": 0.75, "decoys": "related",
}


PANGENOME_STRAIN_DEFAULTS = {
    "strains": False, "strain_distance": 0.10,
    "strain_min_core_depth": 10.0, "strain_min_proportion": 0.05,
    "strain_min_informative": 50,
}


def add_pangenome_arguments(parser):
    parser.add_argument("--pangenome-annotate", default="", metavar="SOURCES",
                        help="Comma-separated annotation sources: " + ", ".join(PANGENOME_ANNOTATION_SOURCES))
    for name, default in {**PANGENOME_DEFAULTS, **PANGENOME_PROFILE_DEFAULTS, **PANGENOME_STRAIN_DEFAULTS}.items():
        option = "--pangenome-" + name.replace("_", "-")
        kwargs = {"default": default, "help": f"Pangenome {name.replace('_', ' ')}. Default: {default}"}
        if name == "profile":
            kwargs["help"] = "Map reads to the pangenome gene catalogue and generate per-sample presence and copy-number tables. Default: False"
        if name == "decoys":
            kwargs["help"] = "Decoy genomes: all includes every non-pangenome cluster, related includes only close relatives, and none omits decoys. Related protects accuracy with a smaller, faster index; none is fastest but can overestimate low-abundance species. Default: related"
            kwargs["choices"] = ("all", "related", "none")
        if name == "strains":
            kwargs["help"] = "Enable experimental strain groups, per-sample proportions, co-occurrence, and gene modules/islands; requires --pangenome-profile. Default: False"
        if name == "strain_distance":
            kwargs["help"] = "Maximum full gene-content distance (fraction of genes not shared) for merging reference genomes into a strain group. Default: 0.1"
        if name == "strain_min_core_depth":
            kwargs["help"] = "Minimum species core depth in a sample for strain deconvolution. Default: 10.0"
        if name == "strain_min_proportion":
            kwargs["help"] = "Smallest reported strain-group proportion and co-occurrence presence threshold. Default: 0.05"
        if name == "strain_min_informative":
            kwargs["help"] = "Minimum informative variable families in a sample. Default: 50"
        if isinstance(default, bool):
            kwargs["action"] = argparse.BooleanOptionalAction
        else:
            kwargs["type"] = str if name == "decoys" else nonnegative_float if name in PANGENOME_PROFILE_DEFAULTS or (name in PANGENOME_STRAIN_DEFAULTS and isinstance(default, float)) else type(default)
            if name == "cov_mode":
                kwargs["choices"] = (0, 1, 2)
        parser.add_argument(option, **kwargs)


def build_parser():
    parser = RichArgumentParser(
        prog="drakkar",
        description="Drakkar: A Snakemake-based workflow for sequencing analysis",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("--version", action="version", version=f"drakkar {__version__}")
    subparsers = parser.add_subparsers(dest="command", help="Available workflows")
    
    # Define subcommands for each workflow
    subparser_complete = subparsers.add_parser("complete", help="Run the end-to-end workflow from raw reads to catalog, profiling, and annotation outputs")
    subparser_complete.add_argument("-i", "--input", required=False, help="Input directory")
    subparser_complete.add_argument("-f", "--file", required=False, help="Sample detail file, tab- or comma-separated (required if no input directory is provided)")
    subparser_complete.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    complete_reference_group = subparser_complete.add_mutually_exclusive_group()
    complete_reference_group.add_argument("-r", "--reference", required=False, help="Reference host genome FASTA (local path, URL, or NCBI assembly accession such as GCF_000001405.40)")
    complete_reference_group.add_argument("-x", "--reference-index", required=False, help="Tarball containing a reference FASTA and Bowtie2 index files")
    subparser_complete.add_argument("-m", "--mode", required=False, help="Comma-separated list of cataloging modes (e.g. individual,all)")
    subparser_complete.add_argument(
        "-b",
        "--binners",
        required=False,
        default=DEFAULT_CATALOGING_BINNERS,
        help=(
            "Comma-separated list of binners to use for binning. "
            "Options: metabat, maxbin, semibin, comebin. Default: all"
        ),
    )
    subparser_complete.add_argument("-t", "--type", required=False, default="genomes", help="Either genomes or pangenomes profiling type. Default: genomes")
    subparser_complete.add_argument(
        "--annotation-type",
        dest="annotation_type",
        required=False,
        default="taxonomy,function",
        help=(
            "Comma-separated annotation targets. Options: taxonomy, function, genes, clusters, "
            "gifter, kegg, cazy, pfam, ncbifam, tigrfam, virulence (vfdb), amr, "
            "signalp, dbcan, antismash, card (rgi), defense, mobile (genomad), "
            "network. Default: taxonomy,function"
        ),
    )
    subparser_complete.add_argument(
        "--gtdb-version",
        dest="gtdb_version",
        required=False,
        help="GTDB release number for taxonomy annotation, using GTDB_DB_<version> from config.yaml. Default: GTDB_DB.",
    )
    subparser_complete.add_argument(
        "--gtdb-scratch",
        dest="gtdb_scratch",
        required=False,
        action="store_true",
        help="Write pplacer intermediate files to disk instead of memory, reducing peak RAM at the cost of speed.",
    )
    add_pangenome_arguments(subparser_complete)
    add_annotation_filter_arguments(subparser_complete)
    add_bin_filter_arguments(subparser_complete)
    subparser_complete.add_argument("-c", "--multicoverage", action="store_true", help="Map samples sharing the same coverage group to each other's individual assemblies")
    subparser_complete.add_argument("--fraction", required=False, action='store_true', help="Calculate microbial fraction using singlem")
    subparser_complete.add_argument("--nonpareil", required=False, action='store_true', help="Estimate metagenomic coverage and diversity using Nonpareil during preprocessing")
    subparser_complete.add_argument("--sanitize", required=False, action='store_true', help="Sanitize paired FASTQ files using seqkit sana before quality filtering")
    subparser_complete.add_argument("--subsample", type=subsample_option, help="Subsample raw read pairs first: fraction (0.25), target pairs (50M), or total bases (10Gb)")
    subparser_complete.add_argument("--platform", required=False, default="illumina", choices=["illumina", "bgi"], help="Sequencing platform of the input reads, used to select adapter sequences and read-name handling during preprocessing. Default: illumina")
    subparser_complete.add_argument("-a", "--ani", required=False, type=float, default=0.98, help="ANI threshold for dRep dereplication (-sa). Default: 0.98")
    subparser_complete.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_complete.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_complete.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_complete)
    add_benchmark_argument(subparser_complete)
    add_resource_multiplier_arguments(subparser_complete)
    add_snakemake_override_arguments(subparser_complete)
    
    subparser_preprocessing = subparsers.add_parser("preprocessing", help="Quality-filter reads, optionally remove host sequences, and prepare cleaned datasets for downstream analysis")
    subparser_preprocessing.add_argument("-i", "--input", required=False, help="Input directory (required if no sample detail file is provided)")
    subparser_preprocessing.add_argument("-f", "--file", required=False, help="Sample detail file, tab- or comma-separated (required if no input directory is provided)")
    subparser_preprocessing.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    preprocessing_reference_group = subparser_preprocessing.add_mutually_exclusive_group()
    preprocessing_reference_group.add_argument("-r", "--reference", required=False, help="Reference host genome FASTA (local path, URL, or NCBI assembly accession such as GCF_000001405.40)")
    preprocessing_reference_group.add_argument("-x", "--reference-index", required=False, help="Tarball containing a reference FASTA and Bowtie2 index files")
    subparser_preprocessing.add_argument("--fraction", required=False, action='store_true', help="Calculate microbial fraction using singlem")
    subparser_preprocessing.add_argument("--nonpareil", required=False, action='store_true', help="Estimate metagenomic coverage and diversity using Nonpareil")
    subparser_preprocessing.add_argument("--sanitize", required=False, action='store_true', help="Sanitize paired FASTQ files using seqkit sana before quality filtering")
    subparser_preprocessing.add_argument("--subsample", type=subsample_option, help="Subsample raw read pairs first: fraction (0.25), target pairs (50M), or total bases (10Gb)")
    subparser_preprocessing.add_argument("--platform", required=False, default="illumina", choices=["illumina", "bgi"], help="Sequencing platform of the input reads, used to select adapter sequences and read-name handling during preprocessing. Default: illumina")
    subparser_preprocessing.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_preprocessing.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_preprocessing.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_preprocessing)
    add_benchmark_argument(subparser_preprocessing)
    add_resource_multiplier_arguments(subparser_preprocessing)
    add_snakemake_override_arguments(subparser_preprocessing)
    
    subparser_cataloging = subparsers.add_parser("cataloging", help="Assemble reads, bin genomes, and build the MAG catalog used by downstream workflows")
    subparser_cataloging.add_argument("-i", "--input", required=False, help="Input directory (required if no sample detail file is provided)")
    subparser_cataloging.add_argument("-f", "--file", required=False, help="Sample detail file, tab- or comma-separated (required if no input directory is provided)")
    subparser_cataloging.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_cataloging.add_argument("-m", "--mode", required=False, help="Comma-separated list of cataloging modes (e.g. individual,all)")
    subparser_cataloging.add_argument(
        "-b",
        "--binners",
        required=False,
        default=DEFAULT_CATALOGING_BINNERS,
        help=(
            "Comma-separated list of binners to use for binning. "
            "Options: metabat, maxbin, semibin, comebin. Default: all"
        ),
    )
    add_bin_filter_arguments(subparser_cataloging)
    subparser_cataloging.add_argument("-c", "--multicoverage", action="store_true", help="Map samples sharing the same coverage group to each other's individual assemblies")
    subparser_cataloging.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_cataloging.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_cataloging.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_cataloging)
    add_benchmark_argument(subparser_cataloging)
    add_resource_multiplier_arguments(subparser_cataloging)
    add_snakemake_override_arguments(subparser_cataloging)
    
    subparser_profiling = subparsers.add_parser("profiling", help="Dereplicate MAGs and quantify genome or pangenome abundance across metagenomic samples")
    subparser_profiling.add_argument("-b", "--bins_dir", required=False, help="Directory in which bins (.fa or .fna) are stored")
    subparser_profiling.add_argument("-B", "--bins_file", required=False, help="Text file containing paths to the bins (.fa or .fna)")
    subparser_profiling.add_argument("-r", "--reads_dir", required=False, help="Directory in which metagenomic reads are stored")
    subparser_profiling.add_argument("-R", "--reads_file", required=False, help="Sample detail file, tab- or comma-separated")
    subparser_profiling.add_argument("--subsample", type=subsample_option, help="Subsample supplied read pairs: fraction (0.25), target pairs (50M), or total bases (10Gb)")
    subparser_profiling.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_profiling.add_argument("-t", "--type", required=False, default="genomes", help="Either genomes or pangenomes profiling type. Default: genomes")
    add_pangenome_arguments(subparser_profiling)
    subparser_profiling.add_argument("-f", "--fraction", required=False, action='store_true', help="Calculate microbial fraction using singlem")
    subparser_profiling.add_argument("-a", "--ani", required=False, type=float, default=0.98, help="ANI threshold for dRep dereplication (-sa). Default: 0.98")
    subparser_profiling.add_argument("-n", "--ignore_quality", action="store_true", help="Pass --ignoreGenomeQuality to dRep during profiling")
    subparser_profiling.add_argument("--skip-derep", dest="skip_derep", action="store_true", help="Map the reads against every genome given, without dereplicating them with dRep first (genomes profiling only)")
    subparser_profiling.add_argument("-q", "--quality", type=str, help="CSV/TSV with genome, completeness, contamination columns")
    subparser_profiling.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_profiling.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_profiling.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_profiling)
    add_benchmark_argument(subparser_profiling)
    add_resource_multiplier_arguments(subparser_profiling)
    add_snakemake_override_arguments(subparser_profiling)
    
    subparser_dereplicating = subparsers.add_parser("dereplicating", help="Dereplicate genome collections and export representative MAG FASTA files without mapping reads")
    subparser_dereplicating.add_argument("-b", "--bins_dir", required=False, help="Directory in which bins (.fa or .fna) are stored")
    subparser_dereplicating.add_argument("-B", "--bins_file", required=False, help="Text file containing paths to the bins (.fa or .fna)")
    subparser_dereplicating.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_dereplicating.add_argument("-a", "--ani", required=False, type=float, default=0.98, help="ANI threshold for dRep dereplication (-sa). Default: 0.98")
    subparser_dereplicating.add_argument("-n", "--ignore_quality", action="store_true", help="Pass --ignoreGenomeQuality to dRep during dereplication")
    subparser_dereplicating.add_argument("-q", "--quality", type=str, help="CSV/TSV with genome, completeness, contamination columns")
    subparser_dereplicating.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_dereplicating.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_dereplicating.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_dereplicating)
    add_benchmark_argument(subparser_dereplicating)
    add_resource_multiplier_arguments(subparser_dereplicating)
    add_snakemake_override_arguments(subparser_dereplicating)
    
    subparser_annotating = subparsers.add_parser("annotating", help="Assign taxonomy and functional annotations to MAGs, genes, and derived feature tables")
    subparser_annotating.add_argument("-b", "--bins_dir", required=False, help="Directory in which bins (.fa, .fna or .fasta, optionally including .gz) are stored")
    subparser_annotating.add_argument("-B", "--bins_file", required=False, help="Text file containing paths to the bins (.fa or .fna)")
    subparser_annotating.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_annotating.add_argument(
        "--annotation-type",
        dest="annotation_type",
        required=False,
        default="taxonomy,function",
        help=(
            "Comma-separated annotation targets. Options: taxonomy, function, genes, clusters, "
            "gifter, kegg, cazy, pfam, ncbifam, tigrfam, virulence (vfdb), amr, "
            "signalp, dbcan, antismash, card (rgi), defense, mobile (genomad), "
            "network. Default: taxonomy,function"
        ),
    )
    subparser_annotating.add_argument(
        "--gtdb-version",
        dest="gtdb_version",
        required=False,
        help="GTDB release number for taxonomy annotation, using GTDB_DB_<version> from config.yaml. Default: GTDB_DB.",
    )
    subparser_annotating.add_argument(
        "--gtdb-scratch",
        dest="gtdb_scratch",
        required=False,
        action="store_true",
        help="Write pplacer intermediate files to disk instead of memory, reducing peak RAM at the cost of speed.",
    )
    add_annotation_filter_arguments(subparser_annotating)
    subparser_annotating.add_argument("-e", "--env_path", type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_annotating.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_annotating.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_annotating)
    add_benchmark_argument(subparser_annotating)
    add_resource_multiplier_arguments(subparser_annotating)
    add_snakemake_override_arguments(subparser_annotating)

    subparser_amr = subparsers.add_parser(
        "amr",
        help="Call assembly-level AMR loci with AMRFinderPlus and CARD/RGI, then attach geNomad mobility context",
    )
    subparser_amr.add_argument(
        "-i", "--input", required=False,
        help="Assembly directory: flat FASTAs, one FASTA per child folder, or a Drakkar output containing cataloging/megahit",
    )
    subparser_amr.add_argument(
        "-f", "--file", required=False,
        help="CSV/TSV manifest with assembly_id and assembly_path columns; assembly_type and organism are optional",
    )
    subparser_amr.add_argument(
        "-o", "--output", required=False, default=os.getcwd(),
        help="Output directory. Default is the directory from which drakkar is called.",
    )
    subparser_amr.add_argument(
        "--assembly-type", choices=("metagenome", "isolate"), default="metagenome",
        help="Default assembly type when the manifest does not specify one. It selects Prodigal mode and RGI low-quality handling. Default: metagenome",
    )
    subparser_amr.add_argument(
        "--rgi-alignment-tool", choices=("DIAMOND", "BLAST"), default="DIAMOND",
        help="Protein alignment backend used by RGI. Default: DIAMOND",
    )
    subparser_amr.add_argument(
        "--rgi-include-loose", action="store_true",
        help="Retain CARD Loose hits in addition to Perfect and Strict hits",
    )
    subparser_amr.add_argument(
        "--rgi-include-nudge", action="store_true",
        help="Allow RGI to promote qualifying Loose hits to Strict",
    )
    subparser_amr.add_argument(
        "--genomad-preset", choices=("default", "conservative", "relaxed"), default="default",
        help="geNomad end-to-end score preset. Default: default",
    )
    subparser_amr.add_argument(
        "--genomad-splits", type=positive_int, default=None,
        help="Number of geNomad database splits. Default: GENOMAD_SPLITS from config.yaml",
    )
    subparser_amr.add_argument(
        "--locus-overlap", type=positive_unit_interval_float, default=0.8,
        help="Minimum fraction of the shorter call that must overlap to reconcile two calls into one locus. Default: 0.8",
    )
    subparser_amr.add_argument("-e", "--env_path", type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_amr.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_amr.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_database_check_arguments(subparser_amr)
    add_benchmark_argument(subparser_amr)
    add_resource_multiplier_arguments(subparser_amr)
    add_snakemake_override_arguments(subparser_amr)
    
    subparser_inspecting = subparsers.add_parser("inspecting", help="Combine bins and coverage or mapping inputs into inspection-ready summaries for follow-up exploration")
    subparser_inspecting.add_argument("-b", "--bins_dir", required=False, help="Directory in which bins (.fa or .fna) are stored")
    subparser_inspecting.add_argument("-B", "--bins_file", required=False, help="Text file containing paths to the bins (.fa or .fna)")
    subparser_inspecting.add_argument("-m", "--mapping_dir", required=False, help="Directory containing the mapping (.bam) files")
    subparser_inspecting.add_argument("-c", "--cov_file", required=False, help="Tab-separated file containing mapping coverage per genome per smaple")
    subparser_inspecting.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_inspecting.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_inspecting.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_inspecting.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_benchmark_argument(subparser_inspecting)
    add_resource_multiplier_arguments(subparser_inspecting)
    add_snakemake_override_arguments(subparser_inspecting)
    
    subparser_expressing = subparsers.add_parser("expressing", help="Quantify microbial gene expression from reads against MAG-derived gene predictions")
    subparser_expressing.add_argument("-b", "--bins_dir", required=False, help="Directory in which bins (.fa or .fna) are stored")
    subparser_expressing.add_argument("-B", "--bins_file", required=False, help="Text file containing paths to the bins (.fa or .fna)")
    subparser_expressing.add_argument("-r", "--reads_dir", required=False, help="Directory in which metagenomic reads are stored")
    subparser_expressing.add_argument("-R", "--reads_file", required=False, help="Sample detail file, tab- or comma-separated")
    subparser_expressing.add_argument("--subsample", type=subsample_option, help="Subsample supplied read pairs: fraction (0.25), target pairs (50M), or total bases (10Gb)")
    subparser_expressing.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_expressing.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_expressing.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    subparser_expressing.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    add_benchmark_argument(subparser_expressing)
    add_resource_multiplier_arguments(subparser_expressing)
    add_snakemake_override_arguments(subparser_expressing)
    
    # Arguments shared by every command that launches a database install, so
    # that "update" can drive the same workflow without --directory/--version.
    database_launch_parent = RichArgumentParser(add_help=False)
    database_launch_parent.add_argument("--download-runtime", type=int, default=120, help="Runtime in minutes for the database download/preparation rule (default: 120)")
    database_launch_parent.add_argument("--overwrite", action="store_true", help="Delete a locked output directory and rerun from scratch")
    database_launch_parent.add_argument("-e", "--env_path", type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    database_launch_parent.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    add_benchmark_argument(database_launch_parent)
    add_resource_multiplier_arguments(database_launch_parent)
    add_snakemake_override_arguments(database_launch_parent)

    database_parent = RichArgumentParser(add_help=False, parents=[database_launch_parent])
    database_parent.add_argument("--directory", required=False, help="Base directory where the database release directory will be created (default: DATABASES_DIR/<database> from config.yaml)")
    database_parent.add_argument("--version", required=False, help="Release folder name to create inside --directory (optional for vfdb; defaults to the UTC download date)")
    database_parent.add_argument("--set-default", action="store_true", help="Update config.yaml to use this installed database release by default")
    
    subparser_database = subparsers.add_parser("database", help="Install or update managed annotation database releases used by Drakkar workflows")
    database_subparsers = subparser_database.add_subparsers(dest="database_name", help="Managed databases")
    database_subparsers.required = True
    
    database_kegg = database_subparsers.add_parser("kegg", parents=[database_parent], help="Install or update the KEGG/KOfam database", aliases=["kofams"])
    database_cazy = database_subparsers.add_parser("cazy", parents=[database_parent], help="Install or update the CAZy database")
    database_pfam = database_subparsers.add_parser("pfam", parents=[database_parent], help="Install or update the PFAM database")
    database_ncbifam = database_subparsers.add_parser(
        "ncbifam",
        parents=[database_parent],
        help="Install a versioned full NCBIfam/PGAP HMM release",
    )
    database_tigrfam = database_subparsers.add_parser(
        "tigrfam",
        parents=[database_parent],
        aliases=["tigrfams"],
        help="Install the legacy unversioned TIGRFAM HMM release",
    )
    database_vfdb = database_subparsers.add_parser("vfdb", parents=[database_parent], help="Install or update the VFDB database")
    database_amr = database_subparsers.add_parser("amr", parents=[database_parent], help="Install or update the legacy NCBIfam-AMRFinder HMM database")
    database_amrfinderplus = database_subparsers.add_parser(
        "amrfinderplus",
        parents=[database_parent],
        aliases=["amrfinder"],
        help="Install an AMRFinderPlus runtime database for drakkar amr",
    )
    database_card = database_subparsers.add_parser(
        "card",
        parents=[database_parent],
        help="Install CARD data and load it for local RGI use",
    )

    database_latest = database_subparsers.add_parser("latest", help="Check the upstream sources and report which configured databases are out of date")
    database_latest.add_argument("databases", nargs="*", default=[], help="Databases to check (default: all of them)")
    database_latest.add_argument("--timeout", type=int, default=DEFAULT_LATEST_TIMEOUT, help=f"Seconds to wait for each source before giving up (default: {DEFAULT_LATEST_TIMEOUT})")

    database_update = database_subparsers.add_parser("update", parents=[database_launch_parent], help="Install the newest release of every managed database that is outdated or not yet configured")
    database_update.add_argument("databases", nargs="*", default=[], help="Databases to update (default: all of them)")
    database_update.add_argument("--yes", dest="assume_yes", action="store_true", help="Download and install the releases. Dry run unless this is given")
    database_update.add_argument("--no-set-default", dest="set_default", action="store_false", help="Install the releases without repointing config.yaml at them")
    database_update.add_argument("--timeout", type=int, default=DEFAULT_LATEST_TIMEOUT, help=f"Seconds to wait for each source before giving up (default: {DEFAULT_LATEST_TIMEOUT})")
    
    subparser_environments = subparsers.add_parser("environments", help="Pre-build Drakkar conda environments, or list and prune the ones no longer in use")
    subparser_environments.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_environments.add_argument("--profile", default="local", choices=["local", "slurm"])
    environments_actions = subparser_environments.add_mutually_exclusive_group()
    environments_actions.add_argument("--list", dest="list_environments", action="store_true", help="List the environments deployed in the environment directory and flag the ones no longer used by this Drakkar version")
    environments_actions.add_argument("--prune", dest="prune_environments", action="store_true", help="Delete environments no longer used by this Drakkar version. Dry run unless --yes is given")
    subparser_environments.add_argument("--yes", dest="assume_yes", action="store_true", help="Confirm deletion when running --prune")
    subparser_environments.add_argument("--no-size", dest="no_size", action="store_true", help="Skip directory size computation, which can be slow on shared filesystems")
    add_benchmark_argument(subparser_environments)
    add_resource_multiplier_arguments(subparser_environments)
    add_snakemake_override_arguments(subparser_environments)
    
    subparser_unlock = subparsers.add_parser("unlock", help="Remove a stale Snakemake lock from a Drakkar output directory")
    subparser_unlock.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_unlock.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_unlock.add_argument("-p", "--profile", required=False, default="slurm", help="Snakemake profile. Default is slurm")
    
    subparser_update = subparsers.add_parser("update", help="Reinstall Drakkar from GitHub in the current Python environment")
    subparser_update.add_argument("-e", "--env_path",type=str, help="Path to a shared conda environment directory (default: drakkar install path)")
    subparser_update.add_argument("--skip-deps", action="store_true", help="Skip reinstalling Python package dependencies during the update")
    
    subparser_transfer = subparsers.add_parser("transfer", help="Transfer selected Drakkar outputs to a remote SFTP destination while preserving folder structure")
    subparser_transfer.add_argument("--host", help="SFTP host")
    subparser_transfer.add_argument("--user", help="SFTP user")
    subparser_transfer.add_argument("--port", type=int, default=22, help="SFTP port")
    subparser_transfer.add_argument("-i", "--identity", help="Path to SSH private key")
    subparser_transfer.add_argument("-l", "--local-dir", required=False, default=os.getcwd(), help="Local output directory. Default is the directory from which drakkar is called.")
    subparser_transfer.add_argument("-r", "--remote-dir", required=True, help="Remote base directory for transfer")
    subparser_transfer.add_argument("--erda", action="store_true", help="Use ERDA SFTP defaults")
    subparser_transfer.add_argument("--all", action="store_true", help="Transfer the entire output folder")
    subparser_transfer.add_argument("--data", action="store_true", help="Transfer the output folder excluding .snakemake")
    subparser_transfer.add_argument("--results", action="store_true", help="Transfer configured results files")
    subparser_transfer.add_argument("-a", "--annotations", action="store_true", help="Transfer annotation outputs")
    subparser_transfer.add_argument("-m", "--mags", action="store_true", help="Transfer dereplicated MAGs")
    subparser_transfer.add_argument("-p", "--profile", action="store_true", help="Transfer profiling outputs")
    subparser_transfer.add_argument("-e", "--expression", action="store_true", help="Transfer expression outputs")
    subparser_transfer.add_argument("-b", "--bins", action="store_true", help="Transfer cataloging bins")
    subparser_transfer.add_argument("-v", "--verbose", action="store_true", help="Log each transfer on screen")
    
    subparser_config = subparsers.add_parser("config", help="View, edit or restore the installed workflow/config.yaml used by this Drakkar environment")
    config_actions = subparser_config.add_mutually_exclusive_group(required=True)
    config_actions.add_argument("--view", action="store_true", help="Print workflow/config.yaml")
    config_actions.add_argument("--edit", action="store_true", help="Open workflow/config.yaml in a terminal editor")
    config_actions.add_argument("--restore", action="store_true", help="Write the saved database paths back into workflow/config.yaml after an upgrade replaced it")
    
    subparser_logging = subparsers.add_parser("logging", help="Inspect run metadata, progress summaries, and Snakemake logs to troubleshoot workflows")
    subparser_logging.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory. Default is the directory from which drakkar is called.")
    subparser_logging.add_argument("--run", required=False, help="Specific run ID (YYYYMMDD-HHMMSS) or drakkar_<run_id>.yaml file name")
    subparser_logging.add_argument("--tail", required=False, type=positive_int, default=50, help="Number of log lines to show when --excerpt is used and no failure excerpt is found. Default: 50")
    subparser_logging.add_argument("--summary", action="store_true", help="Print the parsed workflow summary without showing log content")
    subparser_logging.add_argument("--excerpt", action="store_true", help="Print the most recent failure excerpt, or the last --tail lines if no excerpt is found")
    subparser_logging.add_argument("--failures", action="store_true", help="Print the full tabular failure report, including per-job log excerpts")
    subparser_logging.add_argument("--full", action="store_true", help="Print the full Snakemake log")
    subparser_logging.add_argument("--paths", action="store_true", help="List relevant metadata and log paths")
    subparser_logging.add_argument("--list", action="store_true", help="List available workflow runs in the output directory")

    subparser_status = subparsers.add_parser("status", help="Show progress for a Drakkar workflow run")
    subparser_status.add_argument("target", nargs="?", help="Output directory or drakkar_<run_id>.yaml metadata file. Default is the current directory.")
    subparser_status.add_argument("-d", "--directory", "-o", "--output", dest="output", required=False, default=None, help="Output directory to inspect. Default is the directory from which drakkar is called.")
    subparser_status.add_argument("--run", required=False, help="Specific run ID (YYYYMMDD-HHMMSS) or drakkar_<run_id>.yaml file name")
    subparser_status.add_argument("--complete", action="store_true", help="Show all Snakemake rules, including helper rules hidden by default")
    status_view_group = subparser_status.add_mutually_exclusive_group()
    status_view_group.add_argument("--samples", action="store_true", help="Show sample-focused progress only")
    status_view_group.add_argument("--rules", action="store_true", help="Show rule-focused progress only")

    # `report` stays as an alias so the name the command shipped under keeps working.
    subparser_reporting = subparsers.add_parser("reporting", aliases=["report"], help="Build the report database and HTML summary from a Drakkar output directory")
    subparser_reporting.add_argument("-o", "--output", required=False, default=os.getcwd(), help="Output directory to report on. Default is the directory from which drakkar is called.")
    subparser_reporting.add_argument("--sections", required=False, default=None, help="Comma-separated sections to include: preprocessing, cataloging, dereplication, profiling, taxonomy, function, expression, amr, resources, or all. Default: every section with available inputs.")
    subparser_reporting.add_argument("--db-only", dest="db_only", action="store_true", help="Build reporting/drakkar.db without rendering the HTML report")
    subparser_reporting.add_argument("--html-only", dest="html_only", action="store_true", help="Render a new reporting/drakkar_report_<timestamp>.html from an existing reporting/drakkar.db without re-ingesting the source tables")
    subparser_reporting.add_argument("--primary-hits-only", dest="primary_hits_only", action="store_true", help="Keep only rank-1 annotation hits, producing a smaller database at the cost of secondary evidence")
    subparser_reporting.add_argument("--list", dest="list_sections", action="store_true", help="List which report sections the output directory can support, without building anything")
    subparser_reporting.add_argument("--force", action="store_true", help="Delete and rebuild an existing reporting/drakkar.db")
    
    parser.description = "Genome-resolved metagenomics workflows, database setup, and run management."
    _set_help_metadata(
        parser,
        category="Workflow launcher and operations hub",
        examples=[
            "drakkar complete -f input_info.tsv -o drakkar_output",
            "drakkar preprocessing -i reads/ -o drakkar_output",
            "drakkar status -d drakkar_output",
            "drakkar logging -o drakkar_output --summary",
        ],
        command_groups=[
            ("Data Generation and Analysis", ["complete", "preprocessing", "cataloging", "profiling", "dereplicating", "annotating", "amr", "inspecting", "expressing"]),
            ("Operations and Management", ["database", "environments", "status", "reporting", "logging", "transfer", "config", "unlock", "update"]),
        ],
        sections=[
            ("General", ["help", "--version"]),
        ],
    )
    
    subparser_complete.description = "Run preprocessing, cataloging, profiling, and annotation as a single end-to-end workflow."
    _set_help_metadata(
        subparser_complete,
        category="End-to-end workflow",
        examples=[
            "drakkar complete -f input_info.tsv -o drakkar_output",
            "drakkar complete -i reads/ -o drakkar_output -m individual,all",
            "drakkar complete -f input_info.tsv --annotation-type taxonomy,genes -o drakkar_output",
        ],
        sections=[
            ("Input Sources", ["input", "file", "reference", "reference_index"]),
            ("Workflow Scope", ["mode", "binners", "type", "annotation_type", "gtdb_version", "gtdb_scratch", "annotation_evalue", "annotation_identity", "annotation_query_coverage", "annotation_target_coverage", "min_completeness", "max_contamination", "min_bin_length", "max_bin_length", "multicoverage", "fraction", "nonpareil", "sanitize", "subsample", "ani"]),
            ("Pangenome Settings (experimental strains)", ["pangenome_annotate"] + ["pangenome_" + name for name in (*PANGENOME_DEFAULTS, *PANGENOME_PROFILE_DEFAULTS, *PANGENOME_STRAIN_DEFAULTS)]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_preprocessing.description = "Quality-filter reads, optionally remove host reads, and prepare datasets for downstream workflows."
    _set_help_metadata(
        subparser_preprocessing,
        category="Data generation workflow",
        examples=[
            "drakkar preprocessing -i reads/ -o drakkar_output",
            "drakkar preprocessing -f input_info.tsv -r host.fna -o drakkar_output",
            "drakkar preprocessing -f input_info.tsv -r GCF_000001405.40 -o drakkar_output",
        ],
        sections=[
            ("Input Sources", ["input", "file", "reference", "reference_index"]),
            ("Optional Analyses", ["fraction", "nonpareil", "sanitize", "subsample"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_cataloging.description = "Assemble reads, bin genomes, and build the MAG catalog used by later workflows."
    _set_help_metadata(
        subparser_cataloging,
        category="Data generation workflow",
        examples=[
            "drakkar cataloging -i reads/ -o drakkar_output",
            "drakkar cataloging -f input_info.tsv -m individual,all -c -o drakkar_output",
        ],
        sections=[
            ("Input Sources", ["input", "file"]),
            ("Assembly Strategy", ["mode", "binners", "multicoverage"]),
            ("Bin Filtering", ["min_completeness", "max_contamination", "min_bin_length", "max_bin_length"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_profiling.description = "Dereplicate MAGs and quantify genomes or pangenomes across metagenomic samples."
    _set_help_metadata(
        subparser_profiling,
        category="Analysis workflow",
        examples=[
            "drakkar profiling -b genomes/ -R input_info.tsv -o drakkar_output",
            "drakkar profiling -o drakkar_output -a 0.95",
            "drakkar profiling -B bins.txt -R input_info.tsv -q mag_qualities.tsv -o drakkar_output",
        ],
        sections=[
            ("Input Sources", ["bins_dir", "bins_file", "reads_dir", "reads_file"]),
            ("Analysis Settings", ["type", "fraction", "subsample", "ani", "ignore_quality", "quality"]),
            ("Pangenome Settings (experimental strains)", ["pangenome_annotate"] + ["pangenome_" + name for name in (*PANGENOME_DEFAULTS, *PANGENOME_PROFILE_DEFAULTS, *PANGENOME_STRAIN_DEFAULTS)]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_dereplicating.description = "Run only MAG dereplication and export dereplicated genomes without read mapping."
    _set_help_metadata(
        subparser_dereplicating,
        category="Analysis workflow",
        examples=[
            "drakkar dereplicating -b genomes/ -o drakkar_output",
            "drakkar dereplicating -B bins.txt -q mag_qualities.csv -o drakkar_output",
        ],
        sections=[
            ("Input Genomes", ["bins_dir", "bins_file"]),
            ("Dereplication Settings", ["ani", "ignore_quality", "quality"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_annotating.description = "Annotate MAGs with taxonomy and selected functional modules."
    _set_help_metadata(
        subparser_annotating,
        category="Analysis workflow",
        examples=[
            "drakkar annotating -b genomes/ -o drakkar_output",
            "drakkar annotating -B bins.txt --annotation-type taxonomy,kegg,dbcan -o drakkar_output",
        ],
        sections=[
            ("Input Genomes", ["bins_dir", "bins_file"]),
            ("Annotation Scope", ["annotation_type", "gtdb_version", "gtdb_scratch", "annotation_evalue", "annotation_identity", "annotation_query_coverage", "annotation_target_coverage"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )

    subparser_amr.description = (
        "Call antimicrobial-resistance evidence per assembly, reconcile overlapping "
        "AMRFinderPlus and CARD/RGI calls, and attach geNomad plasmid or viral context."
    )
    _set_help_metadata(
        subparser_amr,
        category="Analysis workflow",
        examples=[
            "drakkar amr -i assemblies/ -o amr_output",
            "drakkar amr -i existing_drakkar_output -o amr_output",
            "drakkar amr -f assemblies.tsv --rgi-include-loose -o amr_output",
        ],
        sections=[
            ("Input Assemblies", ["input", "file", "assembly_type"]),
            ("Calling and Reconciliation", ["rgi_alignment_tool", "rgi_include_loose", "rgi_include_nudge", "genomad_preset", "genomad_splits", "locus_overlap"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark", "skip_database_check", "allow_database_change", "allow_annotation_change", "rebuild_stale_annotations"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_inspecting.description = "Combine bins and mapping coverage into inspection-ready summaries."
    _set_help_metadata(
        subparser_inspecting,
        category="Analysis workflow",
        examples=[
            "drakkar inspecting -b genomes/ -m mapping/ -o drakkar_output",
            "drakkar inspecting -B bins.txt -c coverage.tsv -o drakkar_output",
        ],
        sections=[
            ("Input Sources", ["bins_dir", "bins_file", "mapping_dir", "cov_file"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_expressing.description = "Quantify microbial gene expression from reads and MAG references."
    _set_help_metadata(
        subparser_expressing,
        category="Analysis workflow",
        examples=[
            "drakkar expressing -b genomes/ -R input_info.tsv -o drakkar_output",
            "drakkar expressing -B bins.txt -r reads/ -o drakkar_output",
        ],
        sections=[
            ("Input Sources", ["bins_dir", "bins_file", "reads_dir", "reads_file"]),
            ("Analysis Settings", ["subsample"]),
            ("Run Configuration", ["output", "env_path", "profile", "overwrite", "skip_benchmark"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_database.description = "Install a managed database release, or check the configured ones for updates."
    _set_help_metadata(
        subparser_database,
        category="Operations and management",
        examples=[
            "drakkar database latest",
            "drakkar database update --yes",
            "drakkar database update amrfinderplus card --yes",
            "drakkar database kegg --directory /db/kofams --version 2026-02-01",
            "drakkar database vfdb --directory /db/vfdb --set-default",
        ],
        command_groups=[
            (
                "Managed Databases",
                [
                    "kegg", "cazy", "pfam", "ncbifam", "tigrfam", "vfdb",
                    "amr", "amrfinderplus", "card",
                ],
            ),
            ("Version Checks", ["latest", "update"]),
        ],
        sections=[
            ("General", ["help"]),
        ],
    )
    
    database_descriptions = {
        database_kegg: (
            "Install a versioned KEGG/KOfam profile release and prepare the pressed HMM database.",
            [
                "drakkar database kegg --directory /db/kofams --version 2026-02-01",
                "drakkar database kegg --directory /db/kofams --version 2026-02-01 --set-default",
            ],
        ),
        database_cazy: (
            "Install a dbCAN HMM release for CAZy-style annotation and prepare the pressed HMM database.",
            [
                "drakkar database cazy --directory /db/cazy --version V14",
                "drakkar database cazy --directory /db/cazy --version V14 --set-default",
            ],
        ),
        database_pfam: (
            "Install a Pfam release and prepare the pressed HMM database used by annotation rules.",
            [
                "drakkar database pfam --directory /db/pfam --version Pfam37.4",
            ],
        ),
        database_ncbifam: (
            "Install a complete versioned NCBIfam/PGAP HMM library and its profile metadata.",
            [
                "drakkar database ncbifam --directory /db/ncbifam --version 20.0",
                "drakkar database ncbifam --version 20.0 --set-default",
            ],
        ),
        database_tigrfam: (
            "Install the legacy unversioned TIGRFAM library with native trusted cutoffs.",
            [
                "drakkar database tigrfam --directory /db/tigrfam --version 15.0",
                "drakkar database tigrfam --version 15.0 --set-default",
            ],
        ),
        database_vfdb: (
            "Install the latest VFDB protein set and store it under a download-date release folder.",
            [
                "drakkar database vfdb --directory /db/vfdb",
                "drakkar database vfdb --directory /db/vfdb --set-default",
            ],
        ),
        database_amr: (
            "Install a versioned legacy NCBIfam-AMRFinder HMM release used by functional annotation.",
            [
                "drakkar database amr --directory /db/amr --version 2025-07-16.1",
            ],
        ),
        database_amrfinderplus: (
            "Install and index a versioned AMRFinderPlus database compatible with the bundled 4.2.x executable.",
            [
                "drakkar database amrfinderplus --directory /db/amrfinderplus --version 2026-08-07.1",
                "drakkar database amrfinderplus --version 2026-08-07.1 --set-default",
            ],
        ),
        database_card: (
            "Install a versioned CARD archive and load card.json into a release-local RGI database.",
            [
                "drakkar database card --directory /db/card --version 4.0.2",
                "drakkar database card --version 4.0.2 --set-default",
            ],
        ),
    }
    for db_parser, (description, examples) in database_descriptions.items():
        db_parser.description = description
        _set_help_metadata(
            db_parser,
            category="Database management",
            examples=examples,
            sections=[
                ("Release Settings", ["directory", "version", "download_runtime", "set_default"]),
                ("Run Configuration", ["env_path", "profile", "overwrite", "skip_benchmark"]),
                ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
                ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
                ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
            ],
        )

    database_latest.description = "Report which configured databases have a newer release upstream."
    _set_help_metadata(
        database_latest,
        category="Database management",
        examples=[
            "drakkar database latest",
            "drakkar database latest kegg pfam",
        ],
        sections=[
            ("Version Check", ["databases", "timeout"]),
            ("General", ["help"]),
        ],
    )

    database_update.description = "Install the newest release of every managed database that is behind or not yet configured."
    _set_help_metadata(
        database_update,
        category="Database management",
        examples=[
            "drakkar database update",
            "drakkar database update --yes",
            "drakkar database update kegg pfam --yes",
            "drakkar database update amrfinderplus card --yes",
        ],
        sections=[
            ("Update Selection", ["databases", "assume_yes", "set_default", "timeout"]),
            ("Run Configuration", ["download_runtime", "env_path", "profile", "overwrite", "skip_benchmark"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
            ("General", ["help"]),
        ],
    )
    
    subparser_environments.description = "Pre-build workflow conda environments before launching production runs, or inspect the environment directory and remove environments left behind by earlier Drakkar versions."
    _set_help_metadata(
        subparser_environments,
        category="Operations and management",
        examples=[
            "drakkar environments --profile local",
            "drakkar environments -e /shared/drakkar_envs --profile slurm",
            "drakkar environments -e /shared/drakkar_envs --list",
            "drakkar environments -e /shared/drakkar_envs --prune --yes",
        ],
        sections=[
            ("Environment Setup", ["env_path", "profile", "skip_benchmark"]),
            ("Maintenance", ["list_environments", "prune_environments", "assume_yes", "no_size"]),
            ("Resource Scaling", ["memory_multiplier", "time_multiplier"]),
            ("Snakemake Overrides", ["snakemake_latency_wait", "snakemake_jobs", "snakemake_cores", "snakemake_executor", "snakemake_retries", "snakemake_rerun_incomplete", "snakemake_keep_going"]),
            ("SLURM Overrides", ["slurm_partition", "slurm_account", "slurm_constraint", "slurm_nodes", "slurm_nodelist", "slurm_qos", "slurm_extra"]),
        ],
    )
    
    subparser_unlock.description = "Clear a Snakemake lock from an output directory when you are sure no workflow is running."
    _set_help_metadata(
        subparser_unlock,
        category="Operations and management",
        examples=[
            "drakkar unlock -o drakkar_output",
        ],
        sections=[
            ("Target Directory", ["output"]),
            ("Execution", ["env_path", "profile"]),
        ],
    )
    
    subparser_update.description = "Reinstall the current Drakkar package directly from GitHub in the active Python environment."
    _set_help_metadata(
        subparser_update,
        category="Operations and management",
        examples=[
            "drakkar update",
            "drakkar update --skip-deps",
        ],
        sections=[
            ("Execution", ["env_path", "skip_deps"]),
        ],
    )
    
    subparser_transfer.description = "Copy selected Drakkar outputs to an SFTP destination while preserving the project folder structure."
    _set_help_metadata(
        subparser_transfer,
        category="Operations and management",
        examples=[
            "drakkar transfer -l drakkar_output -r remote/project --results --annotations",
            "drakkar transfer --erda -l drakkar_output -r holocamp/project --data -v",
        ],
        sections=[
            ("Connection", ["host", "user", "port", "identity", "erda"]),
            ("Locations", ["local_dir", "remote_dir"]),
            ("What to Transfer", ["all", "data", "results", "annotations", "mags", "profile", "expression", "bins"]),
            ("Display", ["verbose"]),
        ],
    )
    
    subparser_config.description = "View, edit or restore the installed workflow/config.yaml used by the current Drakkar installation."
    _set_help_metadata(
        subparser_config,
        category="Operations and management",
        examples=[
            "drakkar config --view",
            "drakkar config --edit",
            "drakkar config --restore",
        ],
        sections=[
            ("Actions", ["view", "edit", "restore"]),
        ],
    )
    
    subparser_logging.description = "Inspect run metadata and Snakemake logs to troubleshoot failed, interrupted, or incomplete workflows."
    _set_help_metadata(
        subparser_logging,
        category="Operations and management",
        examples=[
            "drakkar logging -o drakkar_output",
            "drakkar logging -o drakkar_output --summary",
            "drakkar logging -o drakkar_output --failures",
            "drakkar logging -o drakkar_output --excerpt",
            "drakkar logging -o drakkar_output --run 20260503-101530 --paths",
        ],
        sections=[
            ("Target Run", ["output", "run"]),
            ("Display Options", ["summary", "failures", "excerpt", "tail", "full", "paths", "list"]),
        ],
    )

    subparser_status.description = "Show rule and sample progress for the latest or selected Drakkar workflow run."
    _set_help_metadata(
        subparser_status,
        category="Operations and management",
        examples=[
            "drakkar status",
            "drakkar status -d drakkar_output --rules",
            "drakkar status drakkar_20260510-032711.yaml --samples",
        ],
        sections=[
            ("Target Run", ["target", "output", "run"]),
            ("Display", ["complete", "samples", "rules"]),
        ],
    )
    
    return parser
