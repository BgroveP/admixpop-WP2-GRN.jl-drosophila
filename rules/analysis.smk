



rule grn:
    input:
        "data/final/geneexpressions.csv",
        "data/final/genotypes.csv",
        jlscript = "src/run_GRN.jl"
    output:
        "results/grn/Q_effects.tsv.gz"
    threads:
        10
    resources:
        mem_mb = 20000,
        runtime = 9000 
    shell:
        r"""
            julia --project=. -t auto {input.jlscript}
        """
