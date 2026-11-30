
# Configfile
configfile: "config.yaml"

#
plinkextensions = ["bim", "fam", "bed"]
DATASETS = list(config.get("datasets", []))
FINALFILES = ["geneexpressions.csv", "genes.csv", "samples.csv", "genotypes.csv", "fixeddesignmatrix.tsv"]

wildcard_constraints:
    dataset = "|".join(DATASETS)

def grn_targets():
    return [f"results/{dataset}/grn/Q_effects.bin.gz" for dataset in (config.get("grn") or {})]

# Downloaded data, final data for every dataset and the GRN analyses listed in config.yaml
rule endpoint:
    input:
        lambda wc: download_files(),
        expand("data/final/{dataset}/{file}", dataset = DATASETS, file = FINALFILES),
        # grn_targets()   # enable when rules/3_analysis.smk is included
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# snakemake file
include: "rules/0_helpers.smk"
include: "rules/1_download.smk"
include: "rules/2_filter.smk"




