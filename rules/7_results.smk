# Results of the GRN.jl run of a dataset (src/results.jl): convergence diagnostics
# (ESS and trace plots of Rvar, Gpi and Qpi), the network (results/{dataset}/grn.tsv)
# with a Circos plot of the gene-gene effects and, for the Pallares datasets, the
# overlap with the previously estimated cis-eQTL. Plots in results/{dataset}/plots/
# (the declared plot names are in RESULTPLOTS in the snakefile).
rule results:
    input:
        "results/{dataset}/grn/Q_effects.bin.gz",
        "data/final/{dataset}/genes.csv",
        "data/final/{dataset}/loci.csv",
        jlscript = "src/results.jl"
    output:
        expand("results/{{dataset}}/plots/{plot}.png", plot = RESULTPLOTS)
    params:
        iterations = config["grn"]["iterations"]
    resources:
        mem_mb = 16000,
        runtime = 120
    shell:
        r"""
        julia --project=. {input.jlscript} {wildcards.dataset} {params.iterations}
        """
