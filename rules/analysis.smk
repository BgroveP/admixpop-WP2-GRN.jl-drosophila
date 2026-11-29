
rule grn:
    input:
        "data/final/{dataset}/geneexpressions.csv",
        "data/final/{dataset}/genotypes.csv",
        "data/final/{dataset}/fixeddesignmatrix.tsv",
        "Project.toml",
        jlscript = "src/run_GRN.jl"
    output:
        "results/{dataset}/grn/Q_effects.bin.gz"
    params:
        datadir = "data/final/{dataset}",
        outdir = "results/{dataset}/grn",
        iterations = lambda wc: config["grn"][wc.dataset]
    threads:
        30
    resources:
        mem_mb = 20000,
        runtime = 9000
    shell:
        r"""
            julia --project=. -t auto {input.jlscript} {params.datadir} {params.outdir} {params.iterations}
        """
