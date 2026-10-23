rule download_geneexpressions:
    output:
        expr = "data/initial/gene_expression_log2.txt"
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
        expand("data/initial/genotypes.{ext}", ext = plinkextensions)
    params:
        bed_url = config["urls"]["genotypes_bed"],
        bim_url = config["urls"]["genotypes_bim"],
        fam_url = config["urls"]["genotypes_fam"],
        output = "data/initial/genotypes"
    shell:
        r"""
            set -euo pipefail
            wget -q --no-check-certificate {params.bed_url} -O {params.output}.bed
            wget -q --no-check-certificate {params.bim_url} -O {params.output}.bim
            wget -q --no-check-certificate {params.fam_url} -O {params.output}.fam        
        """

rule filter_genotypes:
    input:
        expand("data/initial/genotypes.{ext}", ext = plinkextensions)
    output:
        expand("data/filtered/genotypes.{ext}", ext = plinkextensions)
    params:
        infile = "data/initial/genotypes",
        maf = 0.01,
        outfile = "data/filtered/genotypes",
        chromosomes = "2L,2R,3L,3R,4"
    shell:
        r"""
            plink2 --bfile {params.infile}      \
                  --allow-extra-chr             \
                  --maf {params.maf}            \
                  --snps-only just-acgt         \
                  --geno 0                      \
                  --make-bed                    \
                  --chr {params.chromosomes}    \
                  --out {params.outfile}
        """

rule ldprune_genotypes:

    
rule plink2delim:
    input:
         expand("data/filtered/genotypes.{ext}", ext = plinkextensions)
    output:
        "data/filtered/genotypes.raw"
    params:
        inprefix = "data/filtered/genotypes"
    shell:
        r"""
            plink2 --bfile data/filtered/genotypes \
                  --allow-extra-chr                \
                  --export A                       \
                  --out {params.inprefix}
        """
       