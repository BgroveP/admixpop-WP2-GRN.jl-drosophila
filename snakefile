
# Configfile
configfile: "config.yaml"

# 
plinkextensions = ["bim", "fam", "bed"]

# Download the compressed file from Zenodo
rule endpoint:
    input:
        "data/filtered/genotypes.raw",
        "Project.toml",
        "data/initial/gene_expression_log2.txt"
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# 
include: "rules/setup_data.smk"