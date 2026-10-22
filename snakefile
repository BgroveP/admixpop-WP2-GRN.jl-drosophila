
# Configfile
configfile: "config.yaml"

# 
plinkextensions = ["bim", "fam", "bed"]

# Download the compressed file from Zenodo
rule endpoint:
    input:
        expand("data/genotypes_filtered.{ext}", ext = plinkextensions),
        "Project.toml",
        "data/gene_expression_log2.txt"
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# 
include: "rules/setup.smk"