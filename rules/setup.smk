rule genotypes_and_expression_data:
    output:
        expr = config["dirs"]["data"] + "/gene_expression_log2.txt",
        bed = config["dirs"]["data"] + "/genotypes.bed",
        bim = config["dirs"]["data"] + "/genotypes.bim",
        fam = config["dirs"]["data"] + "/genotypes.fam",
    params:
        expr_url = config["urls"]["RNAseq"],
        bed_url = config["urls"]["genotypes_bed"],
        bim_url = config["urls"]["genotypes_bim"],
        fam_url = config["urls"]["genotypes_fam"],
    shell:
        r"""
        set -euo pipefail

        # expression data
        wget -q --no-check-certificate {params.expr_url} -O {output.expr}.gz 
        gunzip {output.expr}.gz

        # genotypes
        wget -q --no-check-certificate {params.bed_url} -O {output.bed}
        wget -q --no-check-certificate {params.bim_url} -O {output.bim}
        wget -q --no-check-certificate {params.fam_url} -O {output.fam}
        wget --no-check-certificate https://quantgenet.msu.edu/dgrp3/data/DGRP-3_final_biallelic-new.vcf.gz -O data/test.vcf.gz
        """

rule julia:
    output:
        "Project.toml"
    input:
        package_setup = "src/setup.jl"
    shell:
        "julia --project=. {input.package_setup}"

rule plink2csv:
    input:
         expand("data/genotypes.{ext}", ext = plinkextensions)
    output:
        ""
    shell:
        r"""
            plink --bfile data/genotypes --recode --out test
        """
       