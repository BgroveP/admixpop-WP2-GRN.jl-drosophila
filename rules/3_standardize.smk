
# Every dataset is brought to the same files in data/standardized/{dataset}/,
# so that all downstream rules are the same for all datasets:
#   genotypes.{bed,bim,fam}  genotypes of the individuals with expressions (plink, IID = genotype id)
#   geneexpression.tsv       samples x genes; header: sample, gene ids
#   samples.tsv              header: sample, genotype
#   fixeddesignmatrix.tsv    fixed-effect design matrix, rows as in samples.tsv
#   genotypes.keep           genotype ids with expressions

# Expressions, samples and fixed effects (dataset-specific script)
def standardize_expressions_input(wildcards):
    d = f"data/initial/{wildcards.dataset}"
    if wildcards.dataset == "dgrp":
        return {"jlscript": "src/standardize_dgrp.jl",
                "data": [f"{d}/geneexpression.txt", f"{d}/genes.tsv"]}
    return {"jlscript": "src/standardize_pallares.jl",
            "data": [f"{d}/geneexpression.fam", f"{d}/geneorder.tsv", f"{d}/genes.tsv", f"{d}/covariates.tsv"]}

rule standardize_expressions:
    input:
        unpack(standardize_expressions_input),
        common = "src/standardize_write.jl"
    output:
        "data/standardized/{dataset}/geneexpression.tsv",
        "data/standardized/{dataset}/samples.tsv",
        "data/standardized/{dataset}/fixeddesignmatrix.tsv",
        "data/standardized/{dataset}/genotypes.keep"
    params:
        outdir = "data/standardized/{dataset}"
    resources:
        mem_mb = 10000
    shell:
        r"""
            julia --project=. {input.jlscript} {params.outdir} {input.data}
        """

# Genotypes: DGRP from the downloaded plink files, Pallares from the phased VCF
def standardize_genotypes_input(wildcards):
    keep = f"data/standardized/{wildcards.dataset}/genotypes.keep"
    if wildcards.dataset == "dgrp":
        return {"geno": expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions), "keep": keep}
    return {"geno": f"data/phased/{wildcards.dataset}/genotypes.vcf.gz", "keep": keep}

def plink_source(wildcards, input):
    if wildcards.dataset == "dgrp":
        return "--bfile data/initial/dgrp/genotypes"
    return f"--vcf {input.geno}"

rule standardize_genotypes:
    input:
        unpack(standardize_genotypes_input)
    output:
        expand("data/standardized/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        source = plink_source,
        outprefix = "data/standardized/{dataset}/genotypes"
    resources:
        mem_mb = 8000
    shell:
        r"""
            plink2 {params.source}             \
                  --allow-extra-chr            \
                  --keep {input.keep}          \
                  --memory {resources.mem_mb}  \
                  --make-bed                   \
                  --out {params.outprefix}
        """
