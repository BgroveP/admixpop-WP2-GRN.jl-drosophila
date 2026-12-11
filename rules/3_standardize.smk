
# Every dataset is brought to the same files in data/standardized/{dataset}/,
# so that all downstream rules are the same for all datasets:
#   genotypes.{bed,bim,fam}  genotypes (plink, IID = genotype id)
#   geneexpression.tsv       samples x genes (all genes). No header
#   samples.tsv              header: sample, genotype. Rows as in geneexpression.tsv
#   covariates.tsv           raw covariates with a header. Rows as in geneexpression.tsv
#   genes.tsv                gene ids of the columns of geneexpression.tsv, one per line
#   genes_subset.tsv         genes to analyse, one per line

# ============================================================
# DGRP
# ============================================================

# DGRP lines with gene expressions (genotype column of samples.tsv).
# The DGRP fam has family ids, so the keep file gets FID and IID from the fam
# (a one-column keep file only matches samples without a family id).
rule standardize_genotypes_dgrp:
    input:
        geno = expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions),
        samples = "data/standardized/dgrp/samples.tsv"
    output:
        expand("data/standardized/dgrp/genotypes.{ext}", ext = plinkextensions)
    params:
        inprefix = "data/initial/dgrp/genotypes",
        outprefix = "data/standardized/dgrp/genotypes"
    resources:
        mem_mb = 8000
    shell:
        r"""
        set -euo pipefail
        awk 'NR == FNR {{ if (FNR > 1) keep[$2]; next }} $2 in keep {{ print $1, $2 }}' \
            {input.samples} {params.inprefix}.fam > {params.outprefix}.keep
        plink2 --bfile {params.inprefix}       \
               --allow-extra-chr               \
               --chr-set 1 no-y no-xy no-mt \
               --keep {params.outprefix}.keep  \
               --memory {resources.mem_mb}     \
               --make-bed                      \
               --out {params.outprefix}
        """

# Samples are named <line>_<sex><replicate> (e.g. 100_F1); the genotype id is line_<line>.
# Covariates: sex, line
rule standardize_expressions_dgrp:
    input:
        expressions = "data/initial/dgrp/geneexpression.txt",
        jlscript = "src/standardize_dgrp.jl"
    output:
        "data/standardized/dgrp/geneexpression.tsv",
        "data/standardized/dgrp/genes.tsv",
        "data/standardized/dgrp/samples.tsv",
        "data/standardized/dgrp/covariates.tsv"
    params:
        outdir = "data/standardized/dgrp"
    resources:
        mem_mb = 10000
    shell:
        r"""
        julia --project=. {input.jlscript} {params.outdir} {input.expressions}
        """

# Genes expressed in the DGRP (Table S2A) and part of an estimated network (Table S5A) in the paper
rule standardize_genes_subset_dgrp:
    input:
        genelist = "data/initial/dgrp/genes.xlsx",
        signif = "data/initial/dgrp/genes_subset.xlsx",
        jlscript = "src/genes_subset_dgrp.jl"
    output:
        "data/standardized/dgrp/genes_subset.tsv"
    resources:
        mem_mb = 4000
    shell:
        r"""
        julia --project=. {input.jlscript} {input.genelist} {input.signif} {output}
        """

# ============================================================
# Pallares (one dataset per tissue: pallares_body, pallares_head)
# ============================================================

# Individuals of the tissue (IID = column 2 of the expression fam), from the
# phased and imputed genotypes of the whole population. All flies are female
# (config: female_only), which is set in the fam (sex 2), so that plink treats
# the X chromosome as diploid.
rule standardize_genotypes_pallares:
    input:
        vcf = "data/phased/pallares_shared/genotypes.vcf.gz",
        fam = "data/initial/{pallares}/geneexpression.fam"
    output:
        expand("data/standardized/{{pallares}}/genotypes.{ext}", ext = plinkextensions)
    params:
        outprefix = "data/standardized/{pallares}/genotypes"
    resources:
        mem_mb = 8000
    shell:
        r"""
        set -euo pipefail
        cut -d ' ' -f 2 {input.fam} > {params.outprefix}.keep
        printf '#IID\tSEX\n' > {params.outprefix}.sex
        awk '{{print $1 "\t2"}}' {params.outprefix}.keep >> {params.outprefix}.sex
        plink2 --vcf {input.vcf}               \
               --allow-extra-chr               \
               --chr-set 1 no-y no-xy no-mt \
               --keep {params.outprefix}.keep  \
               --update-sex {params.outprefix}.sex \
               --memory {resources.mem_mb}     \
               --make-bed                      \
               --out {params.outprefix}
        """

# Expressions are columns 6+ of the fam; gene ids are in the gene order file.
# Covariates: batch (+ numeric covariates for head), from the GEMMA covariate file
rule standardize_expressions_pallares:
    input:
        fam = "data/initial/{pallares}/geneexpression.fam",
        geneorder = "data/initial/{pallares}/geneorder.tsv",
        covariates = "data/initial/{pallares}/covariates.tsv",
        jlscript = "src/standardize_pallares.jl"
    output:
        "data/standardized/{pallares}/geneexpression.tsv",
        "data/standardized/{pallares}/genes.tsv",
        "data/standardized/{pallares}/samples.tsv",
        "data/standardized/{pallares}/covariates.tsv"
    params:
        outdir = "data/standardized/{pallares}"
    resources:
        mem_mb = 10000
    shell:
        r"""
        julia --project=. {input.jlscript} {params.outdir} {input.fam} {input.geneorder} {input.covariates}
        """

# Genes with a cis-eQTL (column "gene" of the GEMMA output), or all genes if
# cis_eqtl_genes_only is false in config.yaml
rule standardize_genes_subset_pallares:
    input:
        geneorder = "data/initial/{pallares}/geneorder.tsv",
        cis_eqtl = "data/initial/{pallares}/cis_eqtl.tsv"
    output:
        "data/standardized/{pallares}/genes_subset.tsv"
    params:
        cis_eqtl_only = config["filters"]["cis_eqtl_genes_only"]
    shell:
        r"""
        set -euo pipefail
        if [ "{params.cis_eqtl_only}" = "True" ]; then
            awk -F '\t' 'NR == 1 {{ for (i = 1; i <= NF; i++) if ($i == "gene") col = i; next }}
                         !seen[$col]++ {{ print $col }}' {input.cis_eqtl} > {output}
        else
            tr -s ' \t' '\n' < {input.geneorder} | sed '/^$/d' > {output}
        fi
        """

# The cis- and trans-eQTL of Pallares et al. (2025) in one table, for the comparison
# with GRN.jl (src/results.jl): the 15 GEMMA columns shared by both tables (chr ... fdr;
# the DeepArk columns of the cis table are dropped) and a column type (cis or trans).
# The gene subset (rule standardize_genes_subset_pallares) still uses the cis-eQTL only.
rule combine_eqtl_pallares:
    input:
        cis = "data/initial/{pallares}/cis_eqtl.tsv",
        trans = "data/initial/{pallares}/trans_eqtl.tsv"
    output:
        "data/standardized/{pallares}/eqtl.tsv"
    shell:
        r"""
        set -euo pipefail
        if [ "$(head -1 {input.cis} | tr -d '\r' | cut -f 1-15)" != "$(head -1 {input.trans} | tr -d '\r' | cut -f 1-15)" ]; then
            echo "The first 15 columns of {input.cis} and {input.trans} differ" >&2
            exit 1
        fi
        printf '%s\ttype\n' "$(head -1 {input.cis} | tr -d '\r' | cut -f 1-15)" > {output}.part
        tail -n +2 {input.cis}   | tr -d '\r' | cut -f 1-15 | awk -v OFS='\t' 'NF {{ print $0, "cis" }}'   >> {output}.part
        tail -n +2 {input.trans} | tr -d '\r' | cut -f 1-15 | awk -v OFS='\t' 'NF {{ print $0, "trans" }}' >> {output}.part
        mv {output}.part {output}
        """
