
# Pallares genotypes: the VCF (all 1289 individuals) has many missing calls.
# Beagle phases the genotypes and imputes the missing calls. 
# Biallelic SNPs on the marker chromosomes (with X: all flies are female). 

rule prefilter_pallares_for_phasing:
    input:
        "data/initial/pallares_shared/genotypes.vcf.gz"
    output:
        "data/phased/pallares_shared/input.vcf.gz"
    params:
        outprefix = "data/phased/pallares_shared/input",
        chromosomes = marker_chromosomes("pallares_shared")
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
        "data/phased/pallares_shared/input.vcf.gz"
    output:
        "data/phased/pallares_shared/genotypes.vcf.gz"
    params:
        outprefix = "data/phased/pallares_shared/genotypes",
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
