
# Configfile
configfile: "config.yaml"

# 
plinkextensions = ["bim", "fam", "bed"]

# Download the compressed file from Zenodo
rule endpoint:
    input:
        config["dirs"]["data"] + "/gene_expression_log2.txt",
        "Project.toml"
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# 
include: "rules/setup.smk"