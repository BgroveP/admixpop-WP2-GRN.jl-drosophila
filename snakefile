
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
RESULTPLOTS = ["ess_histograms", "ess_scatter", "pi_densities", "circos_genes", "circos_grn"]

wildcard_constraints:
    dataset = "|".join(DATASETS),
    pallares = "|".join(PALLARES)

def grn_targets():
    return [f"results/{dataset}/grn/Q_effects.bin.gz" for dataset in DATASETS]

# Standardized and final data (GRN.jl input), the GRN analysis and its diagnostics, for every dataset
rule endpoint:
    input:
        expand("data/standardized/{dataset}/{file}", dataset = DATASETS, file = STANDARDIZEDFILES),
        expand("data/final/{dataset}/{file}", dataset = DATASETS, file = FINALFILES),
        grn_targets(),
        expand("results/{dataset}/grn_nogenegene/Q_effects.bin.gz", dataset = DATASETS),
        expand("results/{dataset}/plots/{plot}.png", dataset = DATASETS, plot = RESULTPLOTS),
        expand("results/{dataset}/grn_nogenegene_results/plots/{plot}.png", dataset = DATASETS, plot = RESULTPLOTS),
        expand("results/{dataset}/grn_nogenegene_results/cis_trans_eqtl.tsv", dataset = DATASETS),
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
include: "rules/6_GRN.smk"
include: "rules/7_results.smk"
