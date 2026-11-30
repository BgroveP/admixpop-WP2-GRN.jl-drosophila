
# All downloads: `snakemake download`
rule download:
    input:
        download_files()

# DGRP (purebred lines): one job per file in config["urls"]["dgrp"]
rule download_dgrp:
    output:
        "data/initial/dgrp/{file}"
    wildcard_constraints:
        file = "|".join(re.escape(f) for f in config["urls"]["dgrp"])
    params:
        url = lambda wc: config["urls"]["dgrp"][wc.file]
    shell:
        r"""
        set -euo pipefail
        wget -q --no-check-certificate "{params.url}" -O {output}
        """

rule gunzip_dgrp:
    input:
        "data/initial/dgrp/geneexpression.txt.gz"
    output:
        "data/initial/dgrp/geneexpression.txt"
    shell:
        "gzip -dc {input} > {output}"

# List of genes (one per line), as for the Pallares dataset:
# genes expressed in the DGRP and part of a network in the paper
rule genelist_dgrp:
    input:
        genelist = "data/initial/dgrp/genelist.xlsx",
        signif = "data/initial/dgrp/genelist_signif.xlsx",
        jlscript = "src/genelist_dgrp.jl"
    output:
        "data/initial/dgrp/genes.tsv"
    resources:
        mem_mb = 4000
    shell:
        r"""
        julia --project=. {input.jlscript} {input.genelist} {input.signif} {output}
        """

# List of genes (one per line) of a Pallares tissue: genes with a cis-eQTL
# (column "gene" of the GEMMA output), or all genes if cis_eqtl_genes_only is false
rule genelist_pallares:
    input:
        geneorder = "data/initial/{pallares}/geneorder.tsv",
        cis_eqtl = "data/initial/{pallares}/cis_eqtl.tsv"
    output:
        "data/initial/{pallares}/genes.tsv"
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

# Pallares (outbred population, Edmond): one job per file and tissue; the local
# name is the key in config["urls"][dataset] and the Edmond file name its value
rule download_pallares:
    output:
        "data/initial/{pallares}/{file}"
    wildcard_constraints:
        pallares = "|".join(PALLARES),
        file = "|".join(re.escape(f) for d in PALLARES for f in pallares_files(d))
    params:
        doi = config["urls"]["pallares"]["doi"],
        api = config["urls"]["pallares"]["api"],
        remote = lambda wc: config["urls"][wc.pallares][wc.file]
    resources:
        runtime = 240
    shell:
        r"""
        set -euo pipefail
        id=$(curl -sSfL "{params.api}/datasets/:persistentId?persistentId={params.doi}" \
             | jq -r --arg f "{params.remote}" \
                  '.data.latestVersion.files[] | select(.dataFile.filename == $f) | .dataFile.id')
        if [ -z "$id" ]; then
            echo "File {params.remote} not found in {params.doi}" >&2
            exit 1
        fi
        curl -sSfL -o {output}.part "{params.api}/access/datafile/$id"
        mv {output}.part {output}
        """
