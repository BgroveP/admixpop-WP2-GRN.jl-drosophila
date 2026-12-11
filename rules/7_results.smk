# Genomic positions of all genes of a dataset, from the FlyBase gene map table of the
# release that matches the genome build of the dataset (config.yaml: flybase). Used to
# keep the autosomal genes (rule filter_geneexpression) and in the plots.
rule gene_positions:
    input:
        genes = "data/standardized/{dataset}/genes.tsv",
        table = lambda wc: f"data/initial/flybase/gene_map_table_fb_{config['flybase']['release'][wc.dataset]}.tsv",
        jlscript = "src/gene_positions.jl"
    output:
        "data/annotation/{dataset}/gene_positions.tsv"
    resources:
        mem_mb = 4000
    shell:
        r"""
        julia --project=. {input.jlscript} {input.genes} {input.table} {output}
        """

# Pallares datasets: the cis- and trans-eQTL of Pallares et al. (2025) (rule
# combine_eqtl_pallares), compared with the GRN.jl eQTL in src/results.jl
def prior_eqtl(wc):
    return [f"data/standardized/{wc.dataset}/eqtl.tsv"] if wc.dataset in PALLARES else []

# Results of the GRN.jl run of a dataset (src/results.jl): convergence diagnostics
# (ESS and trace plots of Rvar, Gpi and Qpi), the network (results/{dataset}/grn.tsv)
# with a Circos plot of the gene-gene effects and, for the Pallares datasets, the
# overlap with the previously estimated cis- and trans-eQTL. Plots in results/{dataset}/plots/
# (the declared plot names are in RESULTPLOTS in the snakefile).
rule results:
    input:
        "results/{dataset}/grn/Q_effects.bin.gz",
        "data/final/{dataset}/genes.csv",
        "data/final/{dataset}/loci.csv",
        "data/annotation/{dataset}/gene_positions.tsv",
        prior_eqtl,
        jlscript = "src/results.jl"
    output:
        expand("results/{{dataset}}/plots/{plot}.png", plot = RESULTPLOTS),
        "results/{dataset}/cis_trans_eqtl.tsv"
    params:
        iterations = config["grn"]["iterations"]
    resources:
        mem_mb = 16000,
        runtime = 120
    shell:
        r"""
        julia --project=. {input.jlscript} {wildcards.dataset} {params.iterations}
        """

# The same results for the GRN.jl run without gene-gene effects (rule grn_nogenegene),
# in results/{dataset}/grn_nogenegene_results/
rule results_nogenegene:
    input:
        "results/{dataset}/grn_nogenegene/Q_effects.bin.gz",
        "data/final/{dataset}/genes.csv",
        "data/final/{dataset}/loci.csv",
        "data/annotation/{dataset}/gene_positions.tsv",
        prior_eqtl,
        jlscript = "src/results.jl"
    output:
        expand("results/{{dataset}}/grn_nogenegene_results/plots/{plot}.png", plot = RESULTPLOTS),
        "results/{dataset}/grn_nogenegene_results/cis_trans_eqtl.tsv"
    params:
        iterations = config["grn"]["iterations"]
    resources:
        mem_mb = 16000,
        runtime = 120
    shell:
        r"""
        julia --project=. {input.jlscript} {wildcards.dataset} {params.iterations} grn_nogenegene
        """
