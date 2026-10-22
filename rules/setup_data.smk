rule download_geneexpressions:
    output:
        expr = "data/gene_expression_log2.txt"
    params:
        expr_url = config["urls"]["RNAseq"]
    shell:
        r"""
            set -euo pipefail
            wget -q --no-check-certificate {params.expr_url} -O {output.expr}.gz 
            gunzip {output.expr}.gz
        """

rule download_genotypes:
    output:
        expand("data/genotypes.{ext}", ext = plinkextensions)
    params:
        bed_url = config["urls"]["genotypes_bed"],
        bim_url = config["urls"]["genotypes_bim"],
        fam_url = config["urls"]["genotypes_fam"],
        output = "data/genotypes"
    shell:
        r"""
            set -euo pipefail
            wget -q --no-check-certificate {params.bed_url} -O {params.output}.bed
            wget -q --no-check-certificate {params.bim_url} -O {params.output}.bim
            wget -q --no-check-certificate {params.fam_url} -O {params.output}.fam        
        """

rule filter_genotypes:
    input:
        expand("data/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/genotypes_filtered.{ext}", ext = plinkextensions)
    params:
        infile = "data/genotypes",
        maf = 0.01,
        outfile = "data/genotypes_filtered"
    shell:
        r"""
            plink --bfile {params.infile} --maf {params.maf} --snps-only just-acgt --make-bed --out {params.outfile}
            plink --bfile data/genotypes          \
                  --allow-extra-chr               \
                  --maf 0.01                      \
                  --snps-only just-acgt           \
                  --make-bed                      \
                  --chr 2L,2R,3L,3R,4             \
                  --out data/genotypes_filtered
        """

rule plink2csv:
    input:
         expand("data/genotypes_filtered.{ext}", ext = plinkextensions)
    output:
        ""
    shell:
        r"""
            plink --bfile data/genotypes_filtered --allow-extra-chr --recodeA --out data/genotypes
        """
       