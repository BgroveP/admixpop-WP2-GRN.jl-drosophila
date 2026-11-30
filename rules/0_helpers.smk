
def pallares_files():
    files = [
        config["outbred"]["outbred"]["genotypes.vcf.gz"],
        config["outbred"]["outbred"]["body.fam"],
        config["outbred"]["outbred"]["body_geneorder.tsv"],
        config["outbred"]["outbred"]["body_covariates.tsv"],
        config["outbred"]["outbred"]["body_cis_eqtl.tsv"],
        config["outbred"]["outbred"]["head.fam"],
        config["outbred"]["outbred"]["head_geneorder.tsv"],
        config["outbred"]["outbred"]["head_covariates.tsv"],
        config["outbred"]["outbred"]["head_cis_eqtl.tsv"]
        ]
    return files
