
# Configfile
configfile: "config.yaml"

# 
plinkextensions = ["bim", "fam", "bed"]

# Download the compressed file from Zenodo
rule endpoint:
    input:
        "results/grn/Q_effects.bin.gz"
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# 
include: "rules/setup_data.smk"
include: "rules/setup_software.smk"
include: "rules/analysis.smk"