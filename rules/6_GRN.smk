
# GRN.jl for every dataset; iterations (start:step:stop) from grn: iterations in config.yaml.
# Output in results/{dataset}/grn/.
rule grn:
    input:
        "data/final/{dataset}/geneexpressions.csv",
        "data/final/{dataset}/genotypes.csv",
        "data/final/{dataset}/fixeddesignmatrix.csv",
        "Project.toml",
        jlscript = "src/run_GRN.jl"
    output:
        "results/{dataset}/grn/Q_effects.bin.gz"
    params:
        datadir = "data/final/{dataset}",
        outdir = "results/{dataset}/grn",
        iterations = config["grn"]["iterations"]
    threads:
        30
    resources:
        mem_mb = 20000,
        runtime = 9000
    shell:
        r"""
            julia --project=. -t {threads} {input.jlscript} {params.datadir} {params.outdir} {params.iterations}
        """

# GRN.jl without gene-gene effects (marker-gene effects only), for comparison with the
# full model; same data and iterations. Output in results/{dataset}/grn_nogenegene/.
# Run with e.g. snakemake results/pallares_body/grn_nogenegene/Q_effects.bin.gz
rule grn_nogenegene:
    input:
        "data/final/{dataset}/geneexpressions.csv",
        "data/final/{dataset}/genotypes.csv",
        "data/final/{dataset}/fixeddesignmatrix.csv",
        "Project.toml",
        jlscript = "src/run_GRN.jl"
    output:
        "results/{dataset}/grn_nogenegene/Q_effects.bin.gz"
    params:
        datadir = "data/final/{dataset}",
        outdir = "results/{dataset}/grn_nogenegene",
        iterations = config["grn"]["iterations"]
    threads:
        30
    resources:
        mem_mb = 20000,
        runtime = 9000
    shell:
        r"""
            julia --project=. -t {threads} {input.jlscript} {params.datadir} {params.outdir} {params.iterations} --no-gene-gene
        """
