
# ============================================================
# Genotype filtering and LD pruning (same rules for all datasets)
# ============================================================
# Settings in config.yaml (filters).

# MAF filtering: biallelic SNPs without missing genotypes on the marker chromosomes
# (autosomes; also X for datasets with only females, see marker_chromosomes)
rule filter_genotypes:
    input:
        expand("data/standardized/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/filtered/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        inprefix = "data/standardized/{dataset}/genotypes",
        outprefix = "data/filtered/{dataset}/genotypes",
        maf = config["filters"]["maf"],
        chromosomes = lambda wc: marker_chromosomes(wc.dataset)
    resources:
        mem_mb = 8000
    shell:
        r"""
        plink2 --bfile {params.inprefix}       \
               --allow-extra-chr               \
               --chr-set 4 no-y no-xy no-mt \
               --chr {params.chromosomes}      \
               --snps-only just-acgt           \
               --max-alleles 2                 \
               --maf {params.maf}              \
               --geno 0                        \
               --memory {resources.mem_mb}     \
               --make-bed                      \
               --out {params.outprefix}
        """

# LD pruning: window size (variants), step size (variants) and r2 threshold
# (filters: ld), passed to plink2 --indep-pairwise
rule prune_genotypes:
    input:
        expand("data/filtered/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/pruned/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        inprefix = "data/filtered/{dataset}/genotypes",
        outprefix = "data/pruned/{dataset}/genotypes",
        window = config["filters"]["ld"]["window"],
        step = config["filters"]["ld"]["step"],
        r2 = config["filters"]["ld"]["r2"]
    resources:
        mem_mb = 8000,
        runtime = 120
    threads:
        4
    shell:
        r"""
        plink2 --bfile {params.inprefix}                                    \
               --allow-extra-chr                                            \
               --chr-set 4 no-y no-xy no-mt \
               --indep-pairwise {params.window} {params.step} {params.r2}   \
               --threads {threads}                                          \
               --memory {resources.mem_mb}                                  \
               --out {params.outprefix}

        plink2 --bfile {params.inprefix}               \
               --allow-extra-chr                       \
               --chr-set 4 no-y no-xy no-mt \
               --extract {params.outprefix}.prune.in   \
               --memory {resources.mem_mb}             \
               --make-bed                              \
               --out {params.outprefix}
        """

# Across-chromosome LD pruning of the pruned genotypes (plink only prunes within
# chromosomes): SNPs in .bim order, a SNP is kept if its r2 with every SNP kept
# so far is below filters: ld: r2_global
rule prune_genotypes_global:
    input:
        geno = expand("data/pruned/{{dataset}}/genotypes.{ext}", ext = plinkextensions),
        jlscript = "src/prune_global.jl"
    output:
        expand("data/selected/{{dataset}}/genotypes.{ext}", ext = plinkextensions)
    params:
        inprefix = "data/pruned/{dataset}/genotypes",
        outprefix = "data/selected/{dataset}/genotypes",
        r2 = config["filters"]["ld"]["r2_global"]
    resources:
        mem_mb = 32000,
        runtime = 240
    threads:
        8
    shell:
        r"""
        set -euo pipefail
        plink2 --bfile {params.inprefix}       \
               --allow-extra-chr               \
               --chr-set 4 no-y no-xy no-mt \
               --export A                      \
               --memory 8000                   \
               --out {params.outprefix}

        julia --project=. -t {threads} {input.jlscript} {params.outprefix}.raw {params.inprefix}.bim \
              {params.r2} {params.outprefix}.prune.in
        rm {params.outprefix}.raw

        plink2 --bfile {params.inprefix}               \
               --allow-extra-chr                       \
               --chr-set 4 no-y no-xy no-mt \
               --extract {params.outprefix}.prune.in   \
               --memory 8000                           \
               --make-bed                              \
               --out {params.outprefix}
        """

# ============================================================
# Gene expression filtering (same rule for all datasets)
# ============================================================
# Genes in the gene subset with a FlyBase position on one of filters: gene_chromosomes
# (autosomes and sex chromosomes; genes without a FlyBase position, e.g. mitochondrial
# or on unmapped scaffolds, are removed); genes that are too
# highly correlated with another gene are removed (genes in column order, a gene is
# kept if its |correlation| with every gene kept so far is below filters: geneexpression_cor)
rule filter_geneexpression:
    input:
        expressions = "data/standardized/{dataset}/geneexpression.tsv",
        genes = "data/standardized/{dataset}/genes.tsv",
        subset = "data/standardized/{dataset}/genes_subset.tsv",
        positions = "data/annotation/{dataset}/gene_positions.tsv",
        jlscript = "src/filter_geneexpression.jl"
    output:
        "data/selected/{dataset}/geneexpression.tsv",
        "data/selected/{dataset}/genes.tsv"
    params:
        maxcor = config["filters"]["geneexpression_cor"],
        chromosomes = config["filters"]["gene_chromosomes"],
        outdir = "data/selected/{dataset}"
    resources:
        mem_mb = 16000
    shell:
        r"""
        julia --project=. {input.jlscript} {input.expressions} {input.genes} {input.subset} \
              {input.positions} {params.chromosomes} {params.maxcor} {params.outdir}
        """
