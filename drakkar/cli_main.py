import json
import os
import subprocess
from pathlib import Path

from drakkar import __version__
from drakkar.cli_context import (
    ERROR,
    INFO,
    READ_ONLY_COMMANDS,
    RESET,
    WORKFLOW_RUN_COMMANDS,
    config_vars,
)
from drakkar.cli_parser import PANGENOME_ANNOTATION_SOURCES, PANGENOME_DEFAULTS, PANGENOME_PROFILE_DEFAULTS, PANGENOME_STRAIN_DEFAULTS, build_parser
from drakkar.cli_validation import (
    build_slurm_resource_overrides,
    build_snakemake_flags,
    normalize_annotation_type,
    normalize_cataloging_binners,
    validate_download_runtime,
    validate_gtdb_version,
    validate_managed_database_version,
)
from drakkar.config_commands import edit_config, restore_config, set_default_database_path, view_config
from drakkar.database_latest import DEFAULT_TIMEOUT as DEFAULT_LATEST_TIMEOUT, run_database_latest
from drakkar.database_update import run_database_update
from drakkar.database_checks import (
    check_database_artifacts,
    check_annotation_provenance,
    check_database_provenance,
    collect_database_provenance,
    module_requirements,
)
from drakkar.database_registry import (
    MANAGED_DATABASES,
    database_base_directory,
    database_release_dir,
    normalize_managed_database_name,
)
from drakkar.environments import run_environments_list, run_environments_prune
from drakkar.amr_inputs import write_amr_assemblies_manifest
from drakkar.output import print, section
from drakkar.output_paths import prepare_output_directory, validate_path
from drakkar.quality import validate_and_write_quality_file
from drakkar.run_logs import run_logging
from drakkar.run_metadata import write_launch_metadata
from drakkar.status import run_status
from drakkar.system_checks import check_screen_session
from drakkar.transfer import run_sftp_transfer
from drakkar.update_command import run_update
from drakkar.utils import (
    argument_preprocessed_to_json,
    argument_references_to_json,
    argument_samples_to_json,
    argument_transcriptome_to_json,
    check_reference_columns,
    display_drakkar,
    file_assemblies_to_json,
    file_bins_to_json,
    file_coverages_to_json,
    file_mags_to_json,
    file_preprocessed_to_json,
    file_references_to_json,
    file_samples_to_json,
    file_transcriptome_to_json,
    is_ncbi_assembly_accession,
    path_bins_to_json,
    path_mags_to_json,
)
from drakkar.workflow_launcher import (
    run_snakemake_amr,
    run_snakemake_annotating,
    run_snakemake_cataloging,
    run_snakemake_database,
    run_snakemake_dereplicating,
    run_snakemake_environments,
    run_snakemake_expressing,
    run_snakemake_inspecting,
    run_snakemake_preprocessing,
    run_snakemake_profiling,
    run_unlock,
)

from drakkar.report import run_report, run_report_probe

def main():
    parser = build_parser()
    args = parser.parse_args()

    pangenome_options = None
    if args.command in ("profiling", "complete"):
        values = {name: getattr(args, "pangenome_" + name) for name in PANGENOME_DEFAULTS}
        if not (0 < values["identity"] <= 1 and 0 < values["coverage"] <= 1):
            parser.error("pangenome identity and coverage must be in (0, 1]")
        if not 1 <= values["sensitivity"] <= 7.5:
            parser.error("pangenome sensitivity must be in [1, 7.5]")
        if not 1 >= values["core"] > values["softcore"] > values["shell"] > 0:
            parser.error("pangenome thresholds must satisfy 1 >= core > softcore > shell > 0")
        if not 0 < values["core_alpha"] < 1 or values["min_genomes"] < 2:
            parser.error("pangenome core-alpha must be in (0, 1) and min-genomes must be at least 2")
        profile = {name: getattr(args, "pangenome_" + name) for name in PANGENOME_PROFILE_DEFAULTS}
        if not 0.9 < profile["nr_identity"] <= 1:
            parser.error("pangenome nr-identity must be in (0.9, 1]")
        if not 0 < profile["min_read_identity"] <= 1:
            parser.error("pangenome min-read-identity must be in (0, 1]")
        if not 0 < profile["min_copy_number"] < float("inf"):
            parser.error("pangenome min-copy-number must be finite and greater than 0")
        if not 0 <= profile["min_core_depth"] < float("inf"):
            parser.error("pangenome min-core-depth must be finite and at least 0")
        if not (0 <= profile["min_core_breadth"] <= 1 and 0 <= profile["min_breadth"] <= 1):
            parser.error("pangenome breadths must be in [0, 1]")
        if not 0 < profile["core_min_frequency"] <= 1:
            parser.error("pangenome core-min-frequency must be in (0, 1]")
        if not 0 <= profile["min_short_breadth"] <= 1:
            parser.error("pangenome min-short-breadth must be in [0, 1]")
        strain = {name: getattr(args, "pangenome_" + name) for name in PANGENOME_STRAIN_DEFAULTS}
        if not 0 < strain["strain_distance"] < 1:
            parser.error("pangenome strain-distance must be in (0, 1)")
        if not 0 <= strain["strain_min_core_depth"] < float("inf"):
            parser.error("pangenome strain-min-core-depth must be finite and at least 0")
        if not 0 < strain["strain_min_proportion"] <= 0.5:
            parser.error("pangenome strain-min-proportion must be in (0, 0.5]")
        if strain["strain_min_informative"] < 5:
            parser.error("pangenome strain-min-informative must be at least 5")
        if strain["strains"] and "pangenomes" in args.type.split(",") and not profile["profile"]:
            parser.error("--pangenome-strains requires --pangenome-profile")
        if not strain["strains"] and any(strain[name] != default for name, default in PANGENOME_STRAIN_DEFAULTS.items() if name != "strains"):
            print("WARNING: pangenome strain options are ignored unless --pangenome-strains is set")
        if not profile["profile"] and any(profile[name] != default for name, default in PANGENOME_PROFILE_DEFAULTS.items() if name != "profile"):
            print("WARNING: pangenome profile options are ignored unless --pangenome-profile is set")
        if getattr(args, "skip_derep", False) and "pangenomes" in args.type.split(","):
            parser.error("--skip-derep only applies to genomes profiling; pangenomes needs dRep")
        sources = list(dict.fromkeys(item.strip().lower() for item in args.pangenome_annotate.split(",") if item.strip()))
        invalid = [item for item in sources if item not in PANGENOME_ANNOTATION_SOURCES]
        if invalid:
            parser.error("--pangenome-annotate contains unsupported sources: " + ", ".join(invalid) + "; supported sources: " + ", ".join(PANGENOME_ANNOTATION_SOURCES))
        args.pangenome_annotate = ",".join(sources)
        if "pangenomes" not in args.type.split(",") and (values != PANGENOME_DEFAULTS or sources or profile["profile"] or strain != PANGENOME_STRAIN_DEFAULTS):
            print("WARNING: pangenome options are ignored unless pangenomes is included in --type")
        pangenome_options = {"PANGENOME_" + name.upper(): value for name, value in values.items()}
        if profile["profile"] and "pangenomes" in args.type.split(","):
            pangenome_options.update({"PANGENOME_" + name.upper(): value for name, value in profile.items()})
        if strain["strains"] and "pangenomes" in args.type.split(","):
            pangenome_options.update({"PANGENOME_" + name.upper(): value for name, value in strain.items()})
        if sources and "pangenomes" in args.type.split(","):
            pangenome_options["PANGENOME_ANNOTATE"] = args.pangenome_annotate
            if getattr(args, "annotation_evalue", None) is not None:
                pangenome_options["annotation_evalue"] = args.annotation_evalue

    # Display ASCII logo before running any command or showing help
    display_drakkar()

    # Listing or pruning the environment directory neither launches Snakemake
    # nor writes to an output directory, so it is treated as a read-only command.
    environments_maintenance = args.command == "environments" and (
        getattr(args, "list_environments", False) or getattr(args, "prune_environments", False)
    )

    # Checking database versions against their upstream sources downloads
    # nothing and touches no output directory, so it skips the screen check and
    # the validation below in the same way the read-only commands do.
    database_version_check = args.command == "database" and getattr(args, "database_name", None) == "latest"

    # A dry-run update downloads nothing, so it skips the screen check the way
    # the read-only commands do. With --yes it launches hours of downloads and
    # the warning applies as usual.
    database_update_dry_run = (
        args.command == "database"
        and getattr(args, "database_name", None) == "update"
        and not getattr(args, "assume_yes", False)
    )

    # Check screen session
    if (
        args.command not in READ_ONLY_COMMANDS
        and not environments_maintenance
        and not database_version_check
        and not database_update_dry_run
    ):
        check_screen_session()

    if database_version_check:
        return run_database_latest(
            getattr(args, "databases", None),
            timeout=getattr(args, "timeout", None) or DEFAULT_LATEST_TIMEOUT,
        )

    path_checks = [
        (getattr(args, "input", None), "Input", True),
        (getattr(args, "file", None), "Sample detail file", False),
        (getattr(args, "bins_dir", None), "Bins directory", True),
        (getattr(args, "bins_file", None), "Bins file", False, True),
        (getattr(args, "reads_dir", None), "Reads directory", True),
        (getattr(args, "reads_file", None), "Reads file", False),
        (getattr(args, "reference", None), "Reference", False, True, True),
        (getattr(args, "reference_index", None), "Reference index tarball", False, True),
        (getattr(args, "cov_file", None), "Coverage file", False),
    ]
    for path_check in path_checks:
        path_value, label, expect_dir, *options = path_check
        allow_url = options[0] if options else False
        allow_accession = options[1] if len(options) > 1 else False
        if not validate_path(path_value, label, expect_dir, allow_url=allow_url, allow_accession=allow_accession):
            return

    ###
    # Declare environment directory
    ###

    env_path = getattr(args, "env_path", None)
    if env_path:
        env_path = env_path
    else:
        if args.command != "update":
            env_path = config_vars['ENVIRONMENTS_DIR']

    if args.command in ("annotating", "complete"):
        normalized_annotation_type = normalize_annotation_type(args.annotation_type)
        if not normalized_annotation_type:
            return
        args.annotation_type = normalized_annotation_type
        normalized_gtdb_version = validate_gtdb_version(getattr(args, "gtdb_version", None))
        if getattr(args, "gtdb_version", None) and not normalized_gtdb_version:
            return
        args.gtdb_version = normalized_gtdb_version

    if args.command in ("cataloging", "complete"):
        normalized_binners = normalize_cataloging_binners(getattr(args, "binners", None))
        if not normalized_binners:
            return
        args.binners = normalized_binners

    database_update_run = args.command == "database" and getattr(args, "database_name", None) == "update"

    if database_update_run:
        normalized_download_runtime = validate_download_runtime(getattr(args, "download_runtime", None))
        if normalized_download_runtime is None:
            return
        args.download_runtime = normalized_download_runtime

    if args.command == "database" and not database_update_run:
        normalized_database_name = normalize_managed_database_name(getattr(args, "database_name", None))
        if not normalized_database_name:
            print(f"{ERROR}ERROR:{RESET} Supported database commands are: {', '.join(MANAGED_DATABASES)}")
            return
        version_was_provided = bool(getattr(args, "version", None))
        normalized_database_version = validate_managed_database_version(normalized_database_name, getattr(args, "version", None))
        if not normalized_database_version:
            return
        normalized_download_runtime = validate_download_runtime(getattr(args, "download_runtime", None))
        if normalized_download_runtime is None:
            return
        if not getattr(args, "directory", None):
            default_directory = database_base_directory(
                normalized_database_name, config_vars.get("DATABASES_DIR")
            )
            if default_directory is None:
                print(f"{ERROR}ERROR:{RESET} No --directory given and DATABASES_DIR is not set in config.yaml.")
                print(f"{INFO}Pass --directory, or set DATABASES_DIR with 'drakkar config --edit'.{RESET}")
                return
            args.directory = str(default_directory)
            print(f"{INFO}INFO:{RESET} No --directory provided; using {args.directory} from DATABASES_DIR.")
        if Path(args.directory).exists() and Path(args.directory).is_file():
            print(f"{ERROR}ERROR:{RESET} --directory must be a directory path, not a file: {args.directory}")
            return
        args.database_name = normalized_database_name
        args.version = normalized_database_version
        args.download_runtime = normalized_download_runtime
        if args.database_name in ("vfdb", "foldseek") and not version_was_provided:
            print(f"{INFO}INFO:{RESET} No --version provided for {args.database_name}; using download date {args.version} (UTC).")

    overwrite_capable_commands = {
        "complete", "preprocessing", "cataloging", "profiling", "dereplicating",
        "annotating", "amr", "inspecting", "expressing", "database",
    }

    if args.command == "transfer":
        output_dir = getattr(args, "local_dir", os.getcwd())
    elif database_update_run:
        # Each release installed by "update" gets its own output directory,
        # prepared inside the loop below.
        output_dir = None
    elif args.command == "database":
        output_dir = database_release_dir(args.database_name, args.directory, args.version)
    else:
        output_dir = getattr(args, "output", os.getcwd())

    if args.command == "amr" and getattr(args, "overwrite", False):
        output_path = Path(output_dir).resolve()
        source_values = [getattr(args, "input", None), getattr(args, "file", None)]
        for source_value in source_values:
            if not source_value:
                continue
            source_path = Path(source_value).resolve()
            if source_path == output_path or output_path in source_path.parents:
                print(
                    f"{ERROR}ERROR:{RESET} --overwrite cannot be used when an AMR input "
                    f"({source_path}) is inside the output directory ({output_path})."
                )
                print(f"{INFO}Choose a separate output directory or rerun without --overwrite.{RESET}")
                return

    if args.command in overwrite_capable_commands and not database_update_run:
        if not prepare_output_directory(output_dir, overwrite=getattr(args, "overwrite", False)):
            return

    # Databases are validated before Snakemake starts: a missing artifact would
    # otherwise surface hours into the run, and a database swap is invisible to
    # Snakemake because the profiles rerun on file timestamps only.
    database_provenance = None
    if args.command in WORKFLOW_RUN_COMMANDS and args.command not in ("database", "environments"):
        database_requirements = module_requirements(args.command, args)
        if not check_database_artifacts(
            database_requirements,
            skip=getattr(args, "skip_database_check", False),
        ):
            return
        database_provenance = collect_database_provenance(database_requirements)
        if not check_database_provenance(
            output_dir,
            database_requirements,
            database_provenance,
            allow_change=getattr(args, "allow_database_change", False),
        ):
            return
        # A source can change which database it uses, or how it parses one,
        # without any database release changing. The annotation manifest is the
        # only record of that, and mtime-based reruns cannot see it either.
        if args.command in ("annotating", "complete"):
            if not check_annotation_provenance(
                output_dir,
                args.annotation_type,
                __version__,
                allow_change=getattr(args, "allow_annotation_change", False),
                rebuild=getattr(args, "rebuild_stale_annotations", False),
            ):
                return

    run_info = None
    if args.command in WORKFLOW_RUN_COMMANDS and not environments_maintenance and not database_update_run:
        run_info = write_launch_metadata(
            args,
            output_dir,
            env_path=locals().get("env_path"),
            databases=database_provenance,
        )
        if not run_info:
            return

    snakemake_flags = build_snakemake_flags(args) if hasattr(args, "snakemake_latency_wait") else ""
    slurm_resources = build_slurm_resource_overrides(args) if hasattr(args, "slurm_partition") else ""

    ###
    # Unlock, update or create environments
    ###

    if args.command == "unlock":
        section("UNLOCKING DRAKKAR DIRECTORY")
        run_unlock(args.command, args.output, args.profile)

    elif args.command == "config":
        if args.view:
            return view_config()
        if args.edit:
            return edit_config()
        if args.restore:
            section("RESTORING DRAKKAR CONFIGURATION")
            return restore_config()
        return 0

    elif args.command == "logging":
        return run_logging(
            args.output,
            run_id=args.run,
            tail=args.tail,
            summary=args.summary,
            excerpt=args.excerpt,
            failures=args.failures,
            full=args.full,
            paths=args.paths,
            list_runs=args.list,
        )

    elif args.command == "status":
        view = "samples" if args.samples else "rules" if args.rules else "both"
        return run_status(
            target=args.target,
            output_dir=args.output,
            run_id=args.run,
            show_complete=args.complete,
            view=view,
        )

    # `report` is the command's original name, kept as a parser alias.
    elif args.command in ("reporting", "report"):
        if args.list_sections:
            return run_report_probe(args.output)
        return run_report(
            args.output,
            sections=args.sections,
            db_only=args.db_only,
            html_only=args.html_only,
            force=args.force,
            primary_hits_only=args.primary_hits_only,
        )

    elif args.command == "transfer":
        section("TRANSFERRING DRAKKAR OUTPUTS")
        run_sftp_transfer(args)
        return

    elif args.command == "update":
        section("UPDATING DRAKKAR")
        return run_update(skip_deps=args.skip_deps)

    elif args.command == "environments":
        if args.list_environments:
            section("LISTING CONDA ENVIRONMENTS")
            return run_environments_list(env_path, compute_size=not args.no_size)

        if args.prune_environments:
            section("PRUNING CONDA ENVIRONMENTS")
            return run_environments_prune(
                env_path,
                assume_yes=args.assume_yes,
                compute_size=not args.no_size,
            )

        section("CREATING CONDA ENVIRONMENTS")
        run_snakemake_environments(
            args.command,
            env_path,
            args.profile,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
        )

    elif database_update_run:
        section("UPDATING DRAKKAR DATABASES")

        def install_database_release(update):
            # One install per release directory, so each keeps its own lock,
            # log, failure report and database_versions.yaml.
            if not prepare_output_directory(update.release_dir, overwrite=args.overwrite):
                return False
            install_info = write_launch_metadata(args, update.release_dir, env_path=env_path)
            if not install_info:
                return False
            try:
                run_snakemake_database(
                    "database",
                    update.release_dir.name,
                    update.release_dir.resolve(),
                    env_path,
                    args.profile,
                    update.name,
                    Path(update.base_directory).resolve(),
                    update.latest,
                    args.download_runtime,
                    args.memory_multiplier,
                    args.time_multiplier,
                    install_info,
                    snakemake_flags=snakemake_flags,
                    slurm_resources=slurm_resources,
                )
            except subprocess.CalledProcessError:
                return False
            if args.set_default:
                for config_key, default_path in set_default_database_path(
                    update.name, Path(update.base_directory).resolve(), update.latest
                ).items():
                    print(f"{INFO}INFO:{RESET} Updated {config_key} in config.yaml to {default_path}")
            return True

        return run_database_update(
            args.databases,
            install=install_database_release,
            timeout=args.timeout or DEFAULT_LATEST_TIMEOUT,
            assume_yes=args.assume_yes,
            set_default=args.set_default,
        )

    elif args.command == "database":
        section("UPDATING DRAKKAR DATABASE")
        release_dir = database_release_dir(args.database_name, args.directory, args.version).resolve()
        project_name = os.path.basename(os.path.normpath(release_dir))
        run_snakemake_database(
            "database",
            project_name,
            release_dir,
            env_path,
            args.profile,
            args.database_name,
            Path(args.directory).resolve(),
            args.version,
            args.download_runtime,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
        )
        if args.set_default:
            updated = set_default_database_path(args.database_name, Path(args.directory).resolve(), args.version)
            for config_key, default_path in updated.items():
                print(f"{INFO}INFO:{RESET} Updated {config_key} in config.yaml to {default_path}")
        return

    else:            
        project_name = os.path.basename(os.path.normpath(args.output))

    ###
    # Assembly-level antimicrobial resistance
    ###

    if args.command == "amr":
        section("STARTING AMR PIPELINE")
        if args.file and args.input:
            print("Both an assembly manifest and input directory were provided.")
            print("DRAKKAR will continue with the assembly manifest.")
        elif args.file:
            print("DRAKKAR will run with the assemblies in the manifest.")
        elif args.input:
            print("DRAKKAR will discover assemblies in the input directory.")

        write_amr_assemblies_manifest(
            output=args.output,
            input_dir=None if args.file else args.input,
            table=args.file,
            default_type=args.assembly_type,
        )
        run_snakemake_amr(
            "amr",
            project_name,
            args.output,
            env_path,
            args.profile,
            assembly_type=args.assembly_type,
            rgi_alignment_tool=args.rgi_alignment_tool,
            rgi_include_loose=args.rgi_include_loose,
            rgi_include_nudge=args.rgi_include_nudge,
            genomad_preset=args.genomad_preset,
            genomad_splits=args.genomad_splits,
            locus_overlap=args.locus_overlap,
            memory_multiplier=args.memory_multiplier,
            time_multiplier=args.time_multiplier,
            run_info=run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
        )
        return

    ###
    # Preprocessing
    ###

    if args.command in ("preprocessing", "complete"):
        section("STARTING PREPROCESSING PIPELINE")

        # Generate raw data dictionaries

        if args.file and args.input:
            print(f"Both sample info file and input directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the sample info file.")
            file_samples_to_json(args.file,args.output,subsample=args.subsample)

        elif args.file and not args.input:
            print(f"DRAKKAR will run with the information provided in the sample info file.")
            file_samples_to_json(args.file,args.output,subsample=args.subsample)

        elif args.input and not args.file:
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will run with the files in the input directory.")
            argument_samples_to_json(args.input,args.output,subsample=args.subsample)

        else:
            print(f"Please provide either an input directory (-i) or a sample info file (-f)")
            return

        # Generate reference genome dictionaries
        reference_argument = getattr(args, "reference", None) or getattr(args, "reference_index", None)
        if getattr(args, "reference_index", None):
            reference_source_label = "reference index tarball"
        elif is_ncbi_assembly_accession(getattr(args, "reference", None) or ""):
            reference_source_label = "NCBI assembly accession"
        else:
            reference_source_label = "reference genome file"

        if args.file and reference_argument:
            if check_reference_columns(args.file):
                print(f"")
                print(f"Both sample info file and {reference_source_label} were provided.")
                print(f"DRAKKAR will continue with the information provided in the sample info file.")
                file_references_to_json(args.file,args.output)
                REFERENCE = True
            else:
                argument_references_to_json(reference_argument,f"{args.output}/data/sample_to_reads1.json",args.output)
                REFERENCE = True

        elif args.file and not reference_argument:
            if check_reference_columns(args.file):
                print(f"")
                print(f"DRAKKAR will extract the reference genome information from the sample info file.")
                file_references_to_json(args.file,args.output)
                REFERENCE = True
            else:
                print(f"")
                print(f"No reference genome information was provided in the info file.")
                print(f"DRAKKAR will run without mapping against a reference genome.")
                REFERENCE = False

        elif reference_argument and not args.file:
            print(f"")
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will use the {reference_source_label}.")
            argument_references_to_json(reference_argument,f"{args.output}/data/sample_to_reads1.json",args.output)
            REFERENCE = True

        else:
            print(f"")
            print(f"Running DRAKKAR without mapping against a reference genome")
            REFERENCE = False

        run_snakemake_preprocessing(
            "preprocessing",
            project_name,
            Path(args.output).resolve(),
            REFERENCE,
            env_path,
            args.profile,
            args.fraction,
            args.nonpareil,
            args.sanitize,
            args.platform,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
            subsample=args.subsample,
        )

    ###
    # Cataloging
    ###

    if args.command in ("cataloging", "complete"):
        section("STARTING CATALOGING PIPELINE")

        # Generate cataloging data dictionaries

        if args.file and args.input:
            print(f"Both sample info file and input directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the input directory.")
            argument_preprocessed_to_json(args.input,args.output)
        elif args.file and not args.input:
            print(f"DRAKKAR will run with the information provided in the sample info file.")
            file_preprocessed_to_json(args.file,args.output)
        elif args.input and not args.file:
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will run with the files in the input directory.")
            argument_preprocessed_to_json(args.input,args.output)
        else:
            print(f"No input information was provided. DRAKKAR will try to guess the location of the preprocessing data")
            if any(os.scandir(f"{args.output}/preprocessing/final")):
                argument_preprocessed_to_json(f"{args.output}/preprocessing/final",args.output)
            else:
                print(f"ERROR: No preprocessed data was found in the output directory.")
                print(f"    Please, provide an input directory or sample info file to proceed.")
                return

        # Generate the assembly dictionary

        with open(f"{args.output}/data/preprocessed_to_reads1.json", "r") as f:
            PREPROCESSED_TO_READS1 = json.load(f)

        samples = list(PREPROCESSED_TO_READS1.keys())
        INDIVIDUAL_MODE=False
        ALL_MODE=False

        if args.mode:
            if "individual" in args.mode:
                INDIVIDUAL_MODE=True
            if "all" in args.mode:
                ALL_MODE=True
        else:
            if not args.file:
                print(f"")
                print(f"No assembly mode (-m) or sample info file (-f) has been provided.")
                print(f"    In consequence, DRAKKAR will run individual assemblies.")
                INDIVIDUAL_MODE=True

        file_assemblies_to_json(args.file,samples,INDIVIDUAL_MODE,ALL_MODE,args.output)

        with open(f"{args.output}/data/assembly_to_samples.json", "r") as f:
            _assembly_check = json.load(f)
        if not _assembly_check and not args.mode:
            print(f"")
            print(f"No assembly information found in the sample info file and no assembly mode (-m) was provided.")
            print(f"    In consequence, DRAKKAR will run individual assemblies.")
            INDIVIDUAL_MODE=True
            file_assemblies_to_json(args.file,samples,INDIVIDUAL_MODE,ALL_MODE,args.output)

        if args.multicoverage:
            with open(f"{args.output}/data/assembly_to_samples.json", "r") as f:
                assembly_to_samples = json.load(f)
            if any(len(group_samples) > 1 for group_samples in assembly_to_samples.values()):
                print(f"{ERROR}ERROR:{RESET} --multicoverage is not compatible with co-assemblies.")
                print("Co-assemblies already use coverage from the samples used to build the assembly.")
                return
            has_coverage = file_coverages_to_json(args.file, samples, args.output)
            if has_coverage:
                print("Coverage groups loaded from the sample info file.")
            else:
                print("No coverage information provided; all samples will be mapped against all assemblies.")

        run_snakemake_cataloging(
            "cataloging",
            project_name,
            Path(args.output).resolve(),
            env_path,
            args.profile,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            binners=args.binners,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
            min_completeness=args.min_completeness,
            max_contamination=args.max_contamination,
            min_bin_length=args.min_bin_length,
            max_bin_length=args.max_bin_length,
        )

    ###
    # Profiling
    ###

    if args.command in ("profiling", "complete"):
        section("STARTING PROFILING PIPELINE")

        # Prepare bin dictionaries

        if args.command in ("profiling"):
            bins_dir = args.bins_dir
            bins_file = args.bins_file

        if args.command in ("complete"):
            bins_dir = None
            bins_file = None

        if bins_dir and bins_file:
            print(f"Both bin path file and bin directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the path file.")
            file_bins_to_json(bins_file,args.output)
        elif bins_file and not bins_dir:
            print(f"DRAKKAR will run with the information provided in the bin info file.")
            print(bins_file)
            file_bins_to_json(bins_file,args.output)
        elif bins_dir and not bins_file:
            print(f"DRAKKAR will run with the bins in the bin directory.")
            path_bins_to_json(bins_dir,args.output)
        else:
            print(f"No bin information was provided. DRAKKAR will try to guess the location of the bins.")
            if os.path.exists(f"{args.output}/cataloging/final/all_bin_paths.txt"):
                file_bins_to_json(f"{args.output}/cataloging/final/all_bin_paths.txt",args.output)
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the preprocessing and cataloging modules were run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an bin file (-B) or directory (-b).")
                return

        # Prepare read dictionaries

        if args.command in ("profiling"):
            reads_dir = args.reads_dir
            reads_file = args.reads_file

        if args.command in ("complete"):
            reads_dir = None
            reads_file = None

        if reads_dir and reads_file:
            print(f"")
            print(f"Both bin path file and input directory were provided.")
            print(f"DRAKKAR will use the reads provided in the file.")
            file_preprocessed_to_json(reads_file,args.output,subsample=getattr(args, "subsample", None),enable_subsample=args.command == "profiling")
        elif reads_file and not reads_dir:
            print(f"")
            print(f"DRAKKAR will use the reads provided in the file.")
            file_preprocessed_to_json(reads_file,args.output,subsample=getattr(args, "subsample", None),enable_subsample=args.command == "profiling")
        elif reads_dir and not reads_file:
            print(f"")
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will use the reads from the input directory.")
            argument_preprocessed_to_json(reads_dir,args.output,subsample=getattr(args, "subsample", None))
        else:
            print(f"")
            print(f"No input information was provided. DRAKKAR will try to guess the location of the reads.")
            if any(os.scandir(f"{args.output}/preprocessing/final")):
                argument_preprocessed_to_json(
                    f"{args.output}/preprocessing/final", args.output,
                    subsample=getattr(args, "subsample", None) if args.command == "profiling" else None,
                )
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the preprocessing and cataloging modules were run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an input file (-f) or directory (-i).")
                return

        # Pangenome profiling clusters the genomes with dRep to build its
        # pangenomes, so there is nothing to skip there.
        skip_derep = getattr(args, "skip_derep", False)
        if skip_derep and "pangenomes" in str(args.type).split(","):
            print(f"{ERROR}ERROR:{RESET} --skip-derep only applies to genomes profiling; "
                  f"pangenomes profiling needs dRep to cluster the genomes.")
            return

        quality_file = getattr(args, "quality", None)
        ignore_quality = args.ignore_quality
        if quality_file:
            if not validate_and_write_quality_file(quality_file, args.output):
                return
            ignore_quality = True
        run_snakemake_profiling(
            "profiling",
            project_name,
            args.type,
            args.output,
            env_path,
            args.profile,
            args.fraction,
            args.ani,
            ignore_quality,
            quality_file,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
            skip_derep=skip_derep,
            pangenome_options=pangenome_options,
            subsample=getattr(args, "subsample", None) if args.command == "profiling" else None,
        )

    ###
    # Dereplicating
    ###

    if args.command == "dereplicating":
        section("STARTING DEREPLICATING PIPELINE")

        bins_dir = args.bins_dir
        bins_file = args.bins_file

        if bins_dir and bins_file:
            print(f"Both bin path file and bin directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the path file.")
            file_bins_to_json(bins_file,args.output)
        elif bins_file and not bins_dir:
            print(f"DRAKKAR will run with the information provided in the bin info file.")
            file_bins_to_json(bins_file,args.output)
        elif bins_dir and not bins_file:
            print(f"DRAKKAR will run with the bins in the bin directory.")
            path_bins_to_json(bins_dir,args.output)
        else:
            print(f"No bin information was provided. DRAKKAR will try to guess the location of the bins.")
            if os.path.exists(f"{args.output}/cataloging/final/all_bin_paths.txt"):
                file_bins_to_json(f"{args.output}/cataloging/final/all_bin_paths.txt",args.output)
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the cataloging module was run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an bin file (-B) or directory (-b).")
                return

        quality_file = getattr(args, "quality", None)
        ignore_quality = args.ignore_quality
        if quality_file:
            if not validate_and_write_quality_file(quality_file, args.output):
                return
            ignore_quality = True
        run_snakemake_dereplicating(
            "dereplicating",
            project_name,
            args.output,
            env_path,
            args.profile,
            args.ani,
            ignore_quality,
            quality_file,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
        )

    ###
    # Annotating
    ###

    if args.command in ("annotating", "complete"):
        section("STARTING ANNOTATING PIPELINE")

        if args.command in ("annotating"):
            bins_dir = args.bins_dir
            bins_file = args.bins_file

        if args.command in ("complete"):
            bins_dir = None
            bins_file = None

        # Prepare bin dictionaries
        if bins_dir and bins_file:
            print(f"Both bin path file and input directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the path file.")
            file_mags_to_json(bins_file,args.output)
        elif bins_file and not bins_dir:
            print(f"DRAKKAR will run with the information provided in the sample info file.")
            file_mags_to_json(bins_file,args.output)
        elif bins_dir and not bins_file:
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will run with the files in the input directory.")
            path_mags_to_json(bins_dir,args.output)
        else:
            print(f"No input information was provided. DRAKKAR will try to guess the location of the MAGs.")
            if os.path.exists(f"{args.output}/profiling_genomes/drep/dereplicated_genomes"):
                path_mags_to_json(f"{args.output}/profiling_genomes/drep/dereplicated_genomes",args.output)
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the preprocessing and cataloging modules were run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an input file (-f) or directory (-i).")
                return

        run_snakemake_annotating(
            "annotating",
            project_name,
            args.annotation_type,
            args.output,
            env_path,
            args.profile,
            getattr(args, "gtdb_version", None),
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
            annotation_evalue=args.annotation_evalue,
            annotation_identity=args.annotation_identity,
            annotation_query_coverage=args.annotation_query_coverage,
            annotation_target_coverage=args.annotation_target_coverage,
            gtdb_scratch=getattr(args, "gtdb_scratch", False),
        )

    ###
    # Inspecting
    ###

    if args.command == "inspecting":
        section("STARTING INSPECTING PIPELINE")

        # Prepare bin dictionaries
        if args.bins_dir and args.bins_file:
            print(f"Both bin path file and input directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the path file.")
            file_mags_to_json(args.bins_file,args.output)
        elif args.bins_file and not args.bins_dir:
            print(f"DRAKKAR will run with the information provided in the sample info file.")
            file_mags_to_json(args.bins_file,args.output)
        elif args.bins_dir and not args.bins_file:
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will run with the files in the input directory.")
            path_mags_to_json(args.bins_dir,args.output)
        else:
            print(f"No input information was provided. DRAKKAR will try to guess the location of the MAGs.")
            if os.path.exists(f"{args.output}/profiling_genomes/drep/dereplicated_genomes"):
                path_mags_to_json(f"{args.output}/profiling_genomes/drep/dereplicated_genomes",args.output)
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the preprocessing and cataloging modules were run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an input file (-f) or directory (-i).")
                return
            
        run_snakemake_inspecting(
            "inspecting",
            project_name,
            args.output,
            env_path,
            args.profile,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
        )


    ###
    # Expressing
    ###

    if args.command == "expressing":
        section("STARTING EXPRESSING PIPELINE")

        # Prepare bin dictionaries
        if args.bins_dir and args.bins_file:
            print(f"Both bin path file and input directory were provided.")
            print(f"DRAKKAR will continue with the information provided in the path file.")
            file_mags_to_json(args.bins_file,args.output)
        elif args.bins_file and not args.bins_dir:
            print(f"DRAKKAR will run with the information provided in the sample info file.")
            file_mags_to_json(args.bins_file,args.output)
        elif args.bins_dir and not args.bins_file:
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will run with the files in the input directory.")
            path_mags_to_json(args.bins_dir,args.output)
        else:
            print(f"No input information was provided. DRAKKAR will try to guess the location of the MAGs.")
            if os.path.exists(f"{args.output}/profiling_genomes/drep/dereplicated_genomes"):
                path_mags_to_json(f"{args.output}/profiling_genomes/drep/dereplicated_genomes",args.output)
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the preprocessing and cataloging modules were run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an input file (-f) or directory (-i).")
                return

        # Prepare read dictionaries

        reads_dir = args.reads_dir
        reads_file = args.reads_file

        if reads_dir and reads_file:
            print(f"")
            print(f"Both bin path file and input directory were provided.")
            print(f"DRAKKAR will use the reads provided in the file.")
            file_transcriptome_to_json(reads_file,args.output,subsample=args.subsample)
        elif reads_file and not reads_dir:
            print(f"")
            print(f"DRAKKAR will use the reads provided in the file.")
            file_transcriptome_to_json(reads_file,args.output,subsample=args.subsample)
        elif reads_dir and not reads_file:
            print(f"")
            print(f"No sample info file was provided.")
            print(f"DRAKKAR will use the reads from the input directory.")
            argument_transcriptome_to_json(reads_dir,args.output,subsample=args.subsample)
        else:
            print(f"")
            print(f"No input information was provided. DRAKKAR will try to guess the location of the reads.")
            if any(os.scandir(f"{args.output}/preprocessing/final")):
                argument_transcriptome_to_json(f"{args.output}/preprocessing/final",args.output,subsample=args.subsample)
            else:
                print(f"ERROR: No bin data was found in the output directory.")
                print(f"Make sure that the preprocessing and cataloging modules were run in this directory.")
                print(f"If you want to start from your own bin files, make sure to indicate an input file (-f) or directory (-i).")
                return

        run_snakemake_expressing(
            "expressing",
            project_name,
            args.output,
            env_path,
            args.profile,
            args.memory_multiplier,
            args.time_multiplier,
            run_info,
            snakemake_flags=snakemake_flags,
            slurm_resources=slurm_resources,
            subsample=args.subsample,
        )
