
# Download the DGRP files. The files are named in config.yaml.
rule download_dgrp:
    output:
        "data/initial/dgrp/{file}",
    wildcard_constraints:
        file="|".join(map(re.escape, config["urls"]["dgrp"])),
    params:
        url=lambda wc: config["urls"]["dgrp"][wc.file],
    shell:
        r"""
        set -euo pipefail
        wget -q --no-check-certificate "{params.url}" -O "{output}.tmp"
        if file -b "{output}.tmp" | grep -q gzip; then
            gzip -dc "{output}.tmp" > {output:q}
            rm -f "{output}.tmp"
        else
            mv "{output}.tmp" {output:q}
        fi
        """

# Download Pallares (https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00289-7).
# The data contains two tissues: head or body. The data for these are placed in different folders.
# The files are named in config.yaml.
rule download_pallares:
    output:
        "data/initial/{pallares}/{file}"
    wildcard_constraints:
        pallares = "|".join(PALLARES2),
        file = "|".join(re.escape(f) for d in PALLARES2 for f in pallares_files(d))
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

# FlyBase gene map table of a release (gene coordinates). The URL is in config.yaml.
rule download_flybase:
    output:
        "data/initial/flybase/gene_map_table_fb_{release}.tsv"
    wildcard_constraints:
        release = r"\d{4}_\d{2}"
    params:
        url = lambda wc: config["flybase"]["url"].format(release = wc.release)
    shell:
        r"""
        set -euo pipefail
        curl -sSfL -o {output}.gz.part "{params.url}"
        gzip -dc {output}.gz.part > {output}
        rm -f {output}.gz.part
        """
