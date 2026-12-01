
# Configfile
configfile: "config.yaml"

#
plinkextensions = ["bim", "fam", "bed"]
PALLARES = ["pallares_body", "pallares_head"] 
PALLARES2 = ["pallares_body", "pallares_head", "pallares_shared"] 
DATASETS = ["dgrp"] + PALLARES
DATASETS2 = ["dgrp"] + PALLARES2
STANDARDIZEDFILES = ["geneexpression.tsv", "genes.tsv", "genes_subset.tsv", "samples.tsv", "covariates.tsv",
                     "genotypes.bed", "genotypes.bim", "genotypes.fam"]
FINALFILES = ["geneexpressions.csv", "genotypes.csv", "fixeddesignmatrix.csv", "genes.csv", "loci.csv", "samples.csv"]

wildcard_constraints:
    dataset = "|".join(DATASETS),
    pallares = "|".join(PALLARES)

def grn_targets():
    return [f"results/{dataset}/grn/Q_effects.bin.gz" for dataset in (config.get("grn") or {})]

# Standardized and final data (GRN.jl input) for every dataset (later: the GRN analyses listed in config.yaml)
rule endpoint:
    input:
        expand("data/standardized/{dataset}/{file}", dataset = DATASETS, file = STANDARDIZEDFILES),
        expand("data/final/{dataset}/{file}", dataset = DATASETS, file = FINALFILES),
        # grn_targets()   # enable when rules/6_GRN.smk is included
    output:
        "results/yes.txt",
    shell:
        r"""
        touch {output}
        """

# snakemake file
include: "rules/0_helpers.smk"
include: "rules/1_download.smk"
include: "rules/2_phase.smk"
include: "rules/3_standardize.smk"
include: "rules/4_filter.smk"
include: "rules/5_GRNprep.smk"
