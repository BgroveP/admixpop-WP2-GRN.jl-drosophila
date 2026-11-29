import re

# ============================================================
# Helpers
# ============================================================

def dataset_config(wildcards):
    return config["datasets"][wildcards.dataset]

def outbred_tissue(wildcards):
    ds = dataset_config(wildcards)
    if ds["source"] != "outbred":
        raise ValueError(f"Dataset '{wildcards.dataset}' is not an outbred dataset")
    return config["outbred"]["tissues"][ds["tissue"]]

def outbred_files():
    files = [config["outbred"]["vcf"]]
    for tissue in config["outbred"]["tissues"].values():
        files += list(tissue.values())
    return files

# ============================================================
# Download
# ============================================================

# DGRP (purebred lines): one job per file in config["dgrp"]["urls"]
rule download_dgrp_file:
    output:
        "data/initial/dgrp/{file}"
    wildcard_constraints:
        file = "|".join(re.escape(f) for f in config["dgrp"]["urls"])
    params:
        url = lambda wc: config["dgrp"]["urls"][wc.file]
    shell:
        r"""
        set -euo pipefail
        wget -q --no-check-certificate "{params.url}" -O {output}
        """

rule gunzip_dgrp_geneexpressions:
    input:
        "data/initial/dgrp/gene_expression_log2.txt.gz"
    output:
        "data/initial/dgrp/gene_expression_log2.txt"
    shell:
        "gzip -dc {input} > {output}"

# Outbred population (Edmond): one job per file; the file id is looked up by name
rule download_outbred_file:
    output:
        "data/initial/outbred/{file}"
    wildcard_constraints:
        file = "|".join(re.escape(f) for f in outbred_files())
    params:
        doi = config["outbred"]["doi"],
        api = config["outbred"]["api"]
    resources:
        runtime = 240
    shell:
        r"""
        set -euo pipefail
        id=$(curl -sSfL "{params.api}/datasets/:persistentId?persistentId={params.doi}" \
             | jq -r --arg f "{wildcards.file}" \
                  '.data.latestVersion.files[] | select(.dataFile.filename == $f) | .dataFile.id')
        if [ -z "$id" ]; then
            echo "File {wildcards.file} not found in {params.doi}" >&2
            exit 1
        fi
        curl -sSfL -o {output}.part "{params.api}/access/datafile/$id"
        mv {output}.part {output}
        """

# ============================================================
# Genotype preparation
# ============================================================

# The outbred VCF has many missing calls: impute (and phase) once for the
# whole population; the tissue datasets are subset from it afterwards.
rule phase_outbred_genotypes:
    input:
        "data/initial/outbred/" + config["outbred"]["vcf"]
    output:
        "data/phased/outbred/genotypes.vcf.gz"
    params:
        outprefix = "data/phased/outbred/genotypes"
    resources:
        mem_mb = 16000,
        runtime = 180
    threads:
        10
    shell:
        "beagle gt={input} impute=true out={params.outprefix} nthreads={threads}"

# Individuals with expression data in an outbred tissue (IID = column 2 of the fam)
rule outbred_sample_list:
    input:
        lambda wc: "data/initial/outbred/" + outbred_tissue(wc)["fam"]
    output:
        "data/filtered/{dataset}/samples.keep"
    shell:
        "cut -d ' ' -f 2 {input} > {output}"

def filter_genotypes_input(wildcards):
    if dataset_config(wildcards)["source"] == "dgrp":
        return expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions)
    return ["data/phased/outbred/genotypes.vcf.gz",
            f"data/filtered/{wildcards.dataset}/samples.keep"]

def plink_source(wildcards, input):
    if dataset_config(wildcards)["source"] == "dgrp":
        return "--bfile data/initial/dgrp/genotypes"
    return f"--vcf {input[0]} --keep {input[1]}"

# MAF filtering (and autosomal SNPs without missing genotypes)
rule filter_genotypes:
    input:
        filter_genotypes_input
    output:
        expand("data/filtered/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        source = plink_source,
        maf = lambda wc: dataset_config(wc)["maf"],
        outprefix = "data/filtered/{dataset}/genotypes",
        chromosomes = config["chromosomes"]
    shell:
        r"""
            plink2 {params.source}              \
                  --allow-extra-chr             \
                  --maf {params.maf}            \
                  --snps-only just-acgt         \
                  --max-alleles 2               \
                  --geno 0                      \
                  --make-bed                    \
                  --chr {params.chromosomes}    \
                  --out {params.outprefix}
        """

# LD pruning
rule prune_genotypes:
    input:
        expand("data/filtered/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/pruned/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        inprefix = "data/filtered/{dataset}/genotypes",
        outprefix = "data/pruned/{dataset}/genotypes",
        windowsize = lambda wc: dataset_config(wc)["ld"]["window"],
        stepsize = lambda wc: dataset_config(wc)["ld"]["step"],
        threshold = lambda wc: dataset_config(wc)["ld"]["r2"]
    shell:
        r"""
        plink2 --bfile {params.inprefix} \
               --indep-pairwise {params.windowsize} {params.stepsize} {params.threshold} \
               --out {params.outprefix}

        plink2 --bfile {params.inprefix} \
               --extract {params.outprefix}.prune.in \
               --make-bed \
               --out {params.outprefix}
        """

rule convert_plink_genotypes_to_delimited:
    input:
        expand("data/pruned/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    output:
        "data/pruned/{dataset}/genotypes.raw"
    params:
        inprefix = "data/pruned/{dataset}/genotypes"
    shell:
        r"""
            plink2 --bfile {params.inprefix}       \
                  --allow-extra-chr                \
                  --export A                       \
                  --out {params.inprefix}
        """

# ============================================================
# Subsetting to the final data
# ============================================================

# Gene expressions. Writes samples.csv: expression sample id, genotype id.
def subset_geneexpressions_input(wildcards):
    if dataset_config(wildcards)["source"] == "dgrp":
        return {"jlscript": "src/subset_geneexpressions_dgrp.jl",
                "data": ["data/initial/dgrp/gene_expression_log2.txt",
                         "data/initial/dgrp/genelist.xlsx",
                         "data/initial/dgrp/genelist_signif.xlsx"]}
    tissue = outbred_tissue(wildcards)
    data = [tissue["fam"], tissue["geneorder"]]
    if config["outbred"]["cis_eqtl_genes_only"]:
        data.append(tissue["cis_eqtl"])
    return {"jlscript": "src/subset_geneexpressions_outbred.jl",
            "data": ["data/initial/outbred/" + f for f in data]}

rule subset_geneexpressions:
    input:
        unpack(subset_geneexpressions_input)
    output:
        "data/final/{dataset}/geneexpressions.csv",
        "data/final/{dataset}/genes.csv",
        "data/final/{dataset}/samples.csv"
    params:
        outdir = "data/final/{dataset}"
    resources:
        mem_mb = 10000,
    shell:
        r"""
            julia --project=. {input.jlscript} {params.outdir} {input.data}
        """

# Genotypes: rows ordered as the expression samples
rule subset_genotypes:
    input:
        raw = "data/pruned/{dataset}/genotypes.raw",
        samples = "data/final/{dataset}/samples.csv",
        jlscript = "src/subset_genotypes.jl"
    output:
        "data/final/{dataset}/genotypes.csv"
    resources:
        mem_mb = 10000,
    shell:
        r"""
            julia --project=. {input.jlscript} {input.raw} {input.samples} {output}
        """

# Fixed-effect design matrix
def fixeddesignmatrix_input(wildcards):
    samples = f"data/final/{wildcards.dataset}/samples.csv"
    if dataset_config(wildcards)["source"] == "dgrp":
        return {"jlscript": "src/fixeddesignmatrix_dgrp.jl", "data": [samples]}
    return {"jlscript": "src/fixeddesignmatrix_outbred.jl",
            "data": [samples, "data/initial/outbred/" + outbred_tissue(wildcards)["covariates"]]}

rule fixeddesignmatrix:
    input:
        unpack(fixeddesignmatrix_input)
    output:
        "data/final/{dataset}/fixeddesignmatrix.tsv"
    resources:
        mem_mb = 5000,
    shell:
        r"""
            julia --project=. {input.jlscript} {output} {input.data}
        """
