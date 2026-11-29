
# Configfile
configfile: "config.yaml"

# 
plinkextensions = ["bim", "fam", "bed"]

# Download the compressed file from Zenodo
rule endpoint:
    input:
        "results/grn_subset/Q_effects.bin.gz",
        "results/grn_varnorm/Q_effects.bin.gz"
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# 
include: "rules/data_download_and_preparation.smk"
include: "rules/analysis.smk"