rule download_data:
    output:
        expand("data/initial/ctrl_headbody.final.bodyonlynorelatedness1.939ind.Sep221.{ext}", ext = plinkextensions),
        expand("data/initial/ctrl_headbody.final.headonlynorelatedness1.940ind.Sep221.{ext}", ext = plinkextensions),
        "data/initial/Nex_Dmel_OutbredPopulation.vcf.gz"
    params:
        doi = "doi:10.17617/3.8JLETW",
        base = "https://edmond.mpg.de/api"
    shell:
        r"""
        cd data/initial
        curl -s "{params.base}/datasets/:persistentId?persistentId={params.doi}" \
        | jq -r '.data.latestVersion.files[] | [.dataFile.id, .dataFile.filename] | @tsv' \
        | while IFS=$'\t' read -r id name; do
            curl -L -o "$name" "{params.base}/access/datafile/$id"
          done
        """

rule phase_genotypes:
    input:
        "data/initial/Nex_Dmel_OutbredPopulation.vcf.gz"
    output:
        "data/phased/genotypes.vcf.gz"
    params:
        "data/phased/genotypes"
    resources:
        mem_mb = 16000,
        runtime = 180
    threads: 
        10
    shell:
        "beagle gt={input} impute=true out={params} nthreads={threads}"

rule unzip_phased_genotypes:
    input:
        "data/phased/genotypes.vcf.gz"
    output:
        "data/phased/genotypes.vcf"
    shell:
        "gzip -d {input}"

rule filter_phased_genotypes:
    input:
        "data/phased/genotypes.vcf"
    output:
        expand("data/filtered/genotypes.{ext}", ext = plinkextensions)
    params:
        maf = 0.1,
        outfile = "data/filtered/genotypes",
        chromosomes = "2L,2R,3L,3R,4"
    shell:
        r"""
            plink2 --vcf {input}      \
                  --allow-extra-chr             \
                  --maf {params.maf}            \
                  --snps-only just-acgt         \
                  --geno 0                      \
                  --make-bed                    \
                  --chr {params.chromosomes}    \
                  --out {params.outfile}
        """

rule prune_filtered_genotypes:
    input:
        expand("data/filtered/genotypes.{ext}", ext=plinkextensions)
    output:
        expand("data/pruned/genotypes.{ext}", ext=plinkextensions)
    params:
        inprefix = "data/filtered/genotypes",
        outprefix = "data/pruned/genotypes",
        windowsize = 4000,
        stepsize = 1,
        threshold = 0.5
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


rule convert_plink_genotypes_to_delimited:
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

rule subset_geneexpressions:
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
