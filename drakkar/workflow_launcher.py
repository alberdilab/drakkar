import shlex
import subprocess
import sys
from pathlib import Path

from drakkar import __version__
from drakkar.cli_context import CONFIG_PATH, DEFAULT_CATALOGING_BINNERS, PACKAGE_DIR, config_vars
from drakkar.cli_validation import bin_filter_args, default_resource_args, resource_config
from drakkar.display import display_end, display_unlock
from drakkar.output import print
from drakkar.run_metadata import run_subprocess_with_logging

def run_unlock(workflow, output_dir, profile):

    unlock_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--configfile {CONFIG_PATH} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--unlock"
    ]

    subprocess.run(unlock_command, shell=False, check=True)
    print(f"The output directory {output_dir} has been succesfully unlocked")
    print(f"You can now rerun a new workflow using any drakkar command:")

def run_snakemake_environments(workflow, env_path, profile, memory_multiplier=1, time_multiplier=1, run_info=None, snakemake_flags="", slurm_resources=""):
    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    cmd = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {Path.cwd()} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} workflow={workflow} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(cmd, run_info=run_info, workflow_name=workflow)

def run_snakemake_preprocessing(
    workflow,
    project_name,
    output_dir,
    reference,
    env_path,
    profile,
    fraction=False,
    nonpareil=False,
    sanitize=False,
    platform="illumina",
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    snakemake_flags="",
    slurm_resources="",
    subsample=None,
):

    """ Run the preprocessing workflow """

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} reference={reference} fraction={fraction} nonpareil={nonpareil} sanitize={sanitize} platform={platform} subsample={shlex.quote(subsample or '')} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--conda-frontend mamba "
        f"--use-conda "
        f"--slurm-delete-logfiles-older-than 0 "
        f"{snakemake_flags}"
    ]

    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)

def run_snakemake_cataloging(
    workflow,
    project_name,
    output_dir,
    env_path,
    profile,
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    binners=DEFAULT_CATALOGING_BINNERS,
    snakemake_flags="",
    slurm_resources="",
    min_completeness=None,
    max_contamination=None,
    min_bin_length=None,
    max_bin_length=None,
):

    """ Run the cataloging workflow """

    bin_filter_config = bin_filter_args(
        min_completeness=min_completeness,
        max_contamination=max_contamination,
        min_bin_length=min_bin_length,
        max_bin_length=max_bin_length,
    )
    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} binners={binners} {bin_filter_config}{resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--conda-frontend mamba "
        f"--use-conda "
        f"{snakemake_flags}"
    ]

    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)

def run_snakemake_cataloging2(
    workflow,
    project_name,
    output_dir,
    env_path,
    profile,
    memory_multiplier=1,
    time_multiplier=1,
    binners=DEFAULT_CATALOGING_BINNERS,
):

    """ Run the cataloging workflow """

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} binners={binners} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--conda-frontend mamba "
        f"--use-conda "
    ]

    process = subprocess.Popen(snakemake_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

    for line in process.stdout:
        print(line, end="")  # Print each line as it comes

    # Wait for the process to finish
    process.wait()

    if process.returncode != 0:
        # Read stderr and print it
        error_message = process.stderr.read()
        if "LockException" in error_message:
            display_unlock()
        else:
            print(f"\nERROR: Snakemake failed with exit code {process.returncode}!", file=sys.stderr)
            sys.exit(1)
    else:
        display_end()

def run_snakemake_profiling(
    workflow,
    project_name,
    profiling_type,
    output_dir,
    env_path,
    profile,
    fraction,
    ani,
    ignore_quality,
    quality_file,
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    snakemake_flags="",
    slurm_resources="",
    skip_derep=False,
    subsample=None,
    pangenome_options=None,
):
    """ Run the profiling workflow """

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    pangenome_config = ""
    if pangenome_options and "pangenomes" in str(profiling_type).split(","):
        pangenome_config = "".join(f"{key}={value} " for key, value in pangenome_options.items())
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} profiling_type={profiling_type} output_dir={output_dir} fraction={fraction} DREP_ANI={ani} subsample={shlex.quote(subsample or '')} "
        f"IGNORE_QUALITY={ignore_quality} QUALITY_FILE={bool(quality_file)} SKIP_DEREP={bool(skip_derep)} {resource_overrides}{pangenome_config}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)

def run_snakemake_dereplicating(
    workflow,
    project_name,
    output_dir,
    env_path,
    profile,
    ani,
    ignore_quality,
    quality_file,
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    snakemake_flags="",
    slurm_resources="",
):
    """ Run the dereplicating workflow """

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} DREP_ANI={ani} IGNORE_QUALITY={ignore_quality} QUALITY_FILE={bool(quality_file)} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)

def run_snakemake_annotating(
    workflow,
    project_name,
    annotating_type,
    output_dir,
    env_path,
    profile,
    gtdb_version=None,
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    snakemake_flags="",
    slurm_resources="",
    annotation_evalue=None,
    annotation_identity=None,
    annotation_query_coverage=None,
    annotation_target_coverage=None,
    gtdb_scratch=False,
):
    """ Run the annotating workflow """

    gtdb_config = f"gtdb_version={gtdb_version} " if gtdb_version else ""
    gtdb_scratch_config = f"gtdb_scratch=True " if gtdb_scratch else ""
    annotation_filter_config = ""
    if annotation_evalue is not None:
        annotation_filter_config += f"annotation_evalue={annotation_evalue} "
    if annotation_identity is not None:
        annotation_filter_config += f"annotation_identity={annotation_identity} "
    if annotation_query_coverage is not None:
        annotation_filter_config += f"annotation_query_coverage={annotation_query_coverage} "
    if annotation_target_coverage is not None:
        annotation_filter_config += f"annotation_target_coverage={annotation_target_coverage} "
    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} annotating_type={annotating_type} output_dir={output_dir} {gtdb_config}{gtdb_scratch_config}{annotation_filter_config}{resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)


def run_snakemake_amr(
    workflow,
    project_name,
    output_dir,
    env_path,
    profile,
    assembly_type="metagenome",
    rgi_alignment_tool="DIAMOND",
    rgi_include_loose=False,
    rgi_include_nudge=False,
    genomad_preset="default",
    genomad_splits=None,
    locus_overlap=0.8,
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    snakemake_flags="",
    slurm_resources="",
):
    """Run the assembly-level AMR and mobility-context workflow."""

    output_dir = Path(output_dir).resolve()
    quote = lambda value: shlex.quote(str(value))
    config_arg = lambda key, value: quote(f"{key}={value}")
    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(
        memory_multiplier, time_multiplier, slurm_resources
    )
    splits_config = (
        f"{config_arg('genomad_splits', genomad_splits)} " if genomad_splits else ""
    )
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {quote(config_vars['SNAKEMAKE_MODULE'])} && "
        "snakemake "
        f"-s {quote(PACKAGE_DIR / 'workflow' / 'Snakefile')} "
        f"--directory {quote(output_dir)} "
        f"--workflow-profile {quote(PACKAGE_DIR / 'profile' / profile)} "
        f"--configfile {quote(CONFIG_PATH)} "
        f"--config {config_arg('package_dir', PACKAGE_DIR)} {config_arg('project_name', project_name)} "
        f"{config_arg('workflow', workflow)} {config_arg('output_dir', output_dir)} "
        f"{config_arg('drakkar_version', __version__)} "
        f"{config_arg('assembly_type', assembly_type)} "
        f"{config_arg('rgi_alignment_tool', rgi_alignment_tool)} "
        f"{config_arg('rgi_include_loose', rgi_include_loose)} "
        f"{config_arg('rgi_include_nudge', rgi_include_nudge)} "
        f"{config_arg('genomad_preset', genomad_preset)} "
        f"{splits_config}{config_arg('locus_overlap', locus_overlap)} "
        f"{resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {quote(env_path)} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(
        snakemake_command, run_info=run_info, workflow_name=workflow
    )

def run_snakemake_inspecting(workflow, project_name, output_dir, env_path, profile, memory_multiplier=1, time_multiplier=1, run_info=None, snakemake_flags="", slurm_resources=""):
    """ Run the inspecting workflow """

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)

def run_snakemake_expressing(workflow, project_name, output_dir, env_path, profile, memory_multiplier=1, time_multiplier=1, run_info=None, snakemake_flags="", slurm_resources="", subsample=None):
    """ Run the expressing workflow """

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} subsample={shlex.quote(subsample or '')} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)

def run_snakemake_database(
    workflow,
    project_name,
    output_dir,
    env_path,
    profile,
    database_name,
    database_directory,
    database_version,
    download_runtime,
    memory_multiplier=1,
    time_multiplier=1,
    run_info=None,
    snakemake_flags="",
    slurm_resources="",
):
    """Run a single database preparation workflow."""

    resource_overrides = resource_config(memory_multiplier, time_multiplier)
    default_resources = default_resource_args(memory_multiplier, time_multiplier, slurm_resources)
    snakemake_command = [
        "/bin/bash", "-c",
        f"module load {config_vars['SNAKEMAKE_MODULE']} && "
        "snakemake "
        f"-s {PACKAGE_DIR / 'workflow' / 'Snakefile'} "
        f"--directory {output_dir} "
        f"--workflow-profile {PACKAGE_DIR / 'profile' / profile} "
        f"--configfile {CONFIG_PATH} "
        f"--config package_dir={PACKAGE_DIR} project_name={project_name} workflow={workflow} output_dir={output_dir} "
        f"database_name={database_name} database_directory={database_directory} database_version={database_version} "
        f"database_download_runtime={download_runtime} {resource_overrides}"
        f"{default_resources}"
        f"--conda-prefix {env_path} "
        f"--use-conda "
        f"{snakemake_flags}"
    ]
    run_subprocess_with_logging(snakemake_command, run_info=run_info, workflow_name=workflow)
