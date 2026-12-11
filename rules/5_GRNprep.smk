
# Input of GRN.jl in data/final/{dataset}/. All matrices are comma-separated
# without header, with one row per sample (rows as in samples.csv):
#   geneexpressions.csv    Y: samples x genes
#   genotypes.csv          M: samples x SNPs (allele counts 0/1/2)
#   fixeddesignmatrix.csv  X: samples x fixed effects
#   genes.csv              gene id of each column of Y
#   loci.csv               SNP id of each column of M
#   samples.csv            sample id, genotype id of each row

# Samples (the standardized samples without header)
rule final_samples:
    input:
        "data/standardized/{dataset}/samples.tsv"
    output:
        "data/final/{dataset}/samples.csv"
    shell:
        r"""
        tail -n +2 {input} | tr '\t' ',' > {output}
        """

# Gene expressions of the selected genes
rule final_geneexpressions:
    input:
        expressions = "data/selected/{dataset}/geneexpression.tsv",
        genes = "data/selected/{dataset}/genes.tsv"
    output:
        expressions = "data/final/{dataset}/geneexpressions.csv",
        genes = "data/final/{dataset}/genes.csv"
    shell:
        r"""
        tr '\t' ',' < {input.expressions} > {output.expressions}
        cp {input.genes} {output.genes}
        """

# Genotypes of the selected SNPs, one row per sample
rule final_genotypes:
    input:
        geno = expand("data/selected/{{dataset}}/genotypes.{ext}", ext = plinkextensions),
        samples = "data/standardized/{dataset}/samples.tsv",
        jlscript = "src/subset_genotypes.jl"
    output:
        "data/final/{dataset}/genotypes.csv",
        "data/final/{dataset}/loci.csv"
    params:
        inprefix = "data/selected/{dataset}/genotypes",
        outdir = "data/final/{dataset}"
    resources:
        mem_mb = 16000
    shell:
        r"""
        set -euo pipefail
        plink2 --bfile {params.inprefix}       \
               --allow-extra-chr               \
               --chr-set 1 no-y no-xy no-mt \
               --export A                      \
               --memory 8000                   \
               --out {params.outdir}/genotypes
        julia --project=. {input.jlscript} {params.outdir}/genotypes.raw {params.inprefix}.bim \
              {input.samples} {params.outdir}
        rm {params.outdir}/genotypes.raw
        """

# Fixed-effect design matrix (dataset-specific model)
# DGRP: intercept + sex (no line effect, see src/fixeddesignmatrix_dgrp.jl)
rule final_designmatrix_dgrp:
    input:
        covariates = "data/standardized/dgrp/covariates.tsv",
        jlscript = "src/fixeddesignmatrix_dgrp.jl"
    output:
        "data/final/dgrp/fixeddesignmatrix.csv"
    resources:
        mem_mb = 4000
    shell:
        r"""
        julia --project=. {input.jlscript} {input.covariates} {output}
        """

# Pallares: intercept + batch (factor) + numeric covariates (head only)
rule final_designmatrix_pallares:
    input:
        covariates = "data/standardized/{pallares}/covariates.tsv",
        jlscript = "src/fixeddesignmatrix_pallares.jl"
    output:
        "data/final/{pallares}/fixeddesignmatrix.csv"
    resources:
        mem_mb = 4000
    shell:
        r"""
        julia --project=. {input.jlscript} {input.covariates} {output}
        """
