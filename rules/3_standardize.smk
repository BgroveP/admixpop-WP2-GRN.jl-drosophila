
# Every dataset is brought to the same files in data/standardized/{dataset}/,
# so that all downstream rules are the same for all datasets:
#   genotypes.{bed,bim,fam}  genotypes of the individuals with expressions (plink, IID = genotype id)
#   geneexpression.tsv       samples x genes. No header
#   samples.tsv              
#   covariates.tsv    
#   genes.tsv      
#   genes_subset.tsv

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

# A one-column --keep file only matches samples without a family id (FID).
# The DGRP fam has FIDs, so the keep file gets FID and IID from the fam.
def plink_fam(wildcards):
    return "data/initial/dgrp/genotypes.fam" if wildcards.dataset == "dgrp" else ""

rule standardize_genotypes_dgrp:
    input:
        expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/standardized/dgrp/genotypes.{ext}", ext = plinkextensions)
    shell:
        "cp {input} {output}"

rule standardize_expressions_dgrp:
    input:
        expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/standardized/dgrp/genotypes.{ext}", ext = plinkextensions)
    shell:
        "cp {input} {output}"

rule standardize_genotypes:
    input:
        unpack(standardize_genotypes_input)
    output:
        expand("data/standardized/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        source = plink_source,
        fam = plink_fam,
        outprefix = "data/standardized/{dataset}/genotypes"
    resources:
        mem_mb = 8000
    shell:
        r"""
            set -euo pipefail
            if [ -n "{params.fam}" ]; then
                awk 'NR == FNR {{ keep[$1]; next }} $2 in keep {{ print $1, $2 }}' \
                    {input.keep} {params.fam} > {params.outprefix}.plinkkeep
            else
                cp {input.keep} {params.outprefix}.plinkkeep
            fi

            plink2 {params.source}             \
                  --allow-extra-chr            \
                  --keep {params.outprefix}.plinkkeep \
                  --memory {resources.mem_mb}  \
                  --make-bed                   \
                  --out {params.outprefix}
        """
