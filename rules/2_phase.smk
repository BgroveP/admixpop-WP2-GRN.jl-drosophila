
# Pallares genotypes: the VCF (all 1289 individuals) has many missing calls.
# Beagle phases the genotypes and imputes the missing calls. 
# Autosomal biallelic SNPs only. 

rule prefilter_pallares:
    input:
        "data/initial/{pallares}/genotypes.vcf.gz"
    output:
        "data/phased/{pallares}/prefiltered.vcf.gz"
    params:
        outprefix = "data/phased/{pallares}/prefiltered",
        chromosomes = config["filters"]["chromosomes"]
    resources:
        mem_mb = 8000
    threads:
        4
    shell:
        r"""
            plink2 --vcf {input}                \
                  --allow-extra-chr             \
                  --vcf-half-call missing       \
                  --chr {params.chromosomes}    \
                  --snps-only just-acgt         \
                  --max-alleles 2               \
                  --threads {threads}           \
                  --memory {resources.mem_mb}   \
                  --export vcf bgz              \
                  --out {params.outprefix}
        """

# Phasing and imputation of the missing genotypes
rule phase_pallares:
    input:
        "data/phased/{pallares}/prefiltered.vcf.gz"
    output:
        "data/phased/{pallares}/genotypes.vcf.gz"
    params:
        outprefix = "data/phased/{pallares}/genotypes",
        javamem = lambda wc, resources: int(resources.mem_mb * 0.9)
    resources:
        mem_mb = 32000,
        runtime = 720
    threads:
        10
    shell:
        r"""
            beagle -Xmx{params.javamem}m gt={input} out={params.outprefix} nthreads={threads}
        """
