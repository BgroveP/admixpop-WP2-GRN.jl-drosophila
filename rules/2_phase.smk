

rule phase_parrales:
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
