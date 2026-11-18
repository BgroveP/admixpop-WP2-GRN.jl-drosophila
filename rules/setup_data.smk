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

rule download_genelist:
    output:
        xlsxfile = "data/initial/genelist.xlsx"
    params:
        xlsxurl = "https://genome.cshlp.org/content/genome/suppl/2020/03/18/gr.257592.119.DC1/Supplemental_Table_S2.xlsx.xlsx"
    shell:
        r"""
        wget -q --no-check-certificate {params.xlsxurl} -O {output.xlsxfile}
        """

rule download_genelist_signif:
    output:
        xlsxfile = "data/initial/genelist_signif.xlsx"
    params:
        xlsxurl = "https://genome.cshlp.org/content/genome/suppl/2020/03/18/gr.257592.119.DC1/Supplemental_Table_S5.xlsx.xlsx"
    shell:
        r"""
        wget -q --no-check-certificate {params.xlsxurl} -O {output.xlsxfile}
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
    input:
        expand("data/filtered/genotypes.{ext}", ext=plinkextensions)
    output:
        expand("data/pruned/genotypes.{ext}", ext=plinkextensions)
    params:
        inprefix = "data/filtered/genotypes",
        outprefix = "data/pruned/genotypes",
        windowsize = 50,
        stepsize = 5,
        threshold = 0.2
    shell:
        r"""
        mkdir -p $(dirname {params.outprefix})

        plink2 --bfile {params.inprefix} \
               --indep-pairwise {params.windowsize} {params.stepsize} {params.threshold} \
               --out {params.outprefix}

        plink2 --bfile {params.inprefix} \
               --extract {params.outprefix}.prune.in \
               --make-bed \
               --out {params.outprefix}
        """


rule plink2delim:
    input:
         expand("data/pruned/genotypes.{ext}", ext = plinkextensions)
    output:
        "data/pruned/genotypes.raw"
    params:
        inprefix = "data/pruned/genotypes"
    shell:
        r"""
            plink2 --bfile {params.inprefix} \
                  --allow-extra-chr                \
                  --export A                       \
                  --out {params.inprefix}
        """

rule final_geneexpressions:
    input:
        "data/initial/gene_expression_log2.txt",
        "data/initial/genelist.xlsx",
        "data/initial/genelist_signif.xlsx",
        jlscript = "src/final_geneexpressions.jl"
    resources:
        mem_mb = 10000,
    output:
        "data/final/geneexpressions.csv",
        "data/final/genes.csv",
        "data/final/genesamples.csv"
    shell:
        r"""
            julia --project=. {input.jlscript}
        """

rule final_genotypes:
    input:
        "data/pruned/genotypes.raw",
        "data/final/genesamples.csv",
        "data/final/genes.csv",
        jlscript = "src/final_genotypes.jl"
    resources:
        mem_mb = 10000,
    output:
        "data/final/genotypes.csv"
    shell:
        r"""
            julia --project=. {input.jlscript}
        """

rule final_fixeddesignmatrix:
    input:
        "data/final/genesamples.csv",
        jlscript = "src/final_fixeddesignmatrix.jl"
    resources:
        mem_mb = 5000,
    output:
        "data/final/fixeddesignmatrix.tsv"
    shell:
        r"""
            julia --project=. {input.jlscript}
        """
