# Toy pipeline that only declares environments.
#
# The env rules are chained (env1 -> env2 -> ... ) so that conda solves run one
# at a time. The last marker below is the workflow target, but `rule all` must
# be defined in the Snakefile rather than here: Snakemake's Workflow.include()
# restores the default target after parsing an included file, so a `rule all`
# (or a `default_target: True` directive) placed in this file is ignored and the
# run ends with "Nothing to be done".
PACKAGE_DIR = config["package_dir"]

ENVIRONMENTS_TARGET = "drakkar_environments/env11.txt"

rule env1:
    output:
        f"drakkar_environments/env1.txt"
    threads: 1
    conda: 
        f"{PACKAGE_DIR}/workflow/envs/cataloging.yaml"
    shell:
        """
        echo "Created conda environment for cataloging"
        touch {output}
        """
    
rule env2:
    input:
        f"drakkar_environments/env1.txt"
    output:
        f"drakkar_environments/env2.txt"
    threads: 1
    conda: 
        f"{PACKAGE_DIR}/workflow/envs/profiling_genomes.yaml"
    shell:
        """
        echo "Created conda environment for profiling genomes"
        touch {output}
        """

rule env3:
    input:
        f"drakkar_environments/env2.txt"
    output:
        f"drakkar_environments/env3.txt"
    threads: 1
    conda: 
        f"{PACKAGE_DIR}/workflow/envs/annotating_taxonomy.yaml"
    shell:
        """
        echo "Created conda environment for annotating taxonomy"
        touch {output}
        """

rule env4:
    input:
        f"drakkar_environments/env3.txt"
    output:
        f"drakkar_environments/env4.txt"
    threads: 1
    conda: 
        f"{PACKAGE_DIR}/workflow/envs/annotating_network.yaml"
    shell:
        """
        echo "Created conda environment for annotating network"
        touch {output}
        """

rule env5:
    input:
        f"drakkar_environments/env4.txt"
    output:
        f"drakkar_environments/env5.txt"
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/gtdbtk_tree_pruning.yaml"
    shell:
        """
        echo "Created conda environment for GTDB-Tk tree pruning"
        touch {output}
        """

rule env6:
    input:
        f"drakkar_environments/env5.txt"
    output:
        f"drakkar_environments/env6.txt"
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/comebin.yaml"
    shell:
        """
        echo "Created conda environment for comebin"
        touch {output}
        """

rule env7:
    input:
        f"drakkar_environments/env6.txt"
    output:
        f"drakkar_environments/env7.txt"
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/semibin.yaml"
    shell:
        """
        echo "Created conda environment for semibin"
        touch {output}
        """

rule env8:
    input:
        f"drakkar_environments/env7.txt"
    output:
        f"drakkar_environments/env8.txt"
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/amr_amrfinder.yaml"
    shell:
        """
        echo "Created conda environment for AMRFinderPlus"
        touch {output}
        """

rule env9:
    input:
        f"drakkar_environments/env8.txt"
    output:
        f"drakkar_environments/env9.txt"
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/amr_rgi.yaml"
    shell:
        """
        echo "Created conda environment for CARD/RGI"
        touch {output}
        """

rule env10:
    input:
        f"drakkar_environments/env9.txt"
    output:
        f"drakkar_environments/env10.txt"
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/amr_digest.yaml"
    shell:
        """
        echo "Created conda environment for AMR digestion"
        touch {output}
        """

rule env11:
    input: "drakkar_environments/env10.txt"
    output: "drakkar_environments/env11.txt"
    threads: 1
    conda: f"{PACKAGE_DIR}/workflow/envs/pangenome.yaml"
    shell: "touch {output}"
