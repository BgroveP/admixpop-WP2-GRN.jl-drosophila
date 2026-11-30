
# DGRP (purebred lines): one job per file in config["dgrp"]["urls"]
rule download_dgrp:
    output:
        "data/initial/dgrp/{file}"
    wildcard_constraints:
        file = "|".join(re.escape(f) for f in config["urls"]["dgrp"])
    params:
        url = lambda wc: config["urls"]["urls"][wc.file]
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

# Outbred population (Edmond): one job per file; the file id is looked up by name
rule download_pallares:
    output:
        "data/initial/outbred/{file}"
    wildcard_constraints:
        file = "|".join(re.escape(f) for f in outbred_files())
    params:
        doi = config["urls"]["pallares"]["doi"],
        api = config["urls"]["pallares"]["api"]
    resources:
        runtime = 240
    shell:
        r"""
        set -euo pipefail
        id=$(curl -sSfL "{params.api}/datasets/:persistentId?persistentId={params.doi}" \
             | jq -r --arg f "{wildcards.file}" \
                  '.data.latestVersion.files[] | select(.dataFile.filename == $f) | .dataFile.id')
        if [ -z "$id" ]; then
            echo "File {wildcards.file} not found in {params.doi}" >&2
            exit 1
        fi
        curl -sSfL -o {output}.part "{params.api}/access/datafile/$id"
        mv {output}.part {output}
        """
