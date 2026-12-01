
# Convergence diagnostics of the GRN.jl run of a dataset (src/results.jl):
# ESS histograms and scatter plots, and trace plots of the residual variances
# (Rvar) and the inclusion probabilities (Gpi, Qpi). Plots in results/{dataset}/plots/
# (the plot names are in RESULTPLOTS in the snakefile).
rule results:
    input:
        "results/{dataset}/grn/Q_effects.bin.gz",
        jlscript = "src/results.jl"
    output:
        expand("results/{{dataset}}/plots/{plot}.png", plot = RESULTPLOTS)
    params:
        grndir = "results/{dataset}/grn",
        plotdir = "results/{dataset}/plots",
        iterations = config["grn"]["iterations"]
    resources:
        mem_mb = 16000,
        runtime = 120
    shell:
        r"""
        julia --project=. {input.jlscript} {params.grndir} {params.plotdir} {params.iterations}
        """
