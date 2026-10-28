



rule grn:
    input:
        "data/final/geneexpressions.csv",
        "data/final/genotypes.csv",
        "data/final/fixeddesignmatrix.tsv",
        "Project.toml",
        jlscript = "src/run_GRN.jl"
    output:
        "results/grn/Q_effects.bin.gz"
    threads:
        20
    resources:
        mem_mb = 20000,
        runtime = 8000 
    shell:
        r"""
            julia --project=. -t auto {input.jlscript}
        """
