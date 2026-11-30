
# Get the list of genes for DGRP (genes found to be part of a GRN)
rule gene_subset_dgrp:
    input:
        genelist = "data/initial/dgrp/genes.xlsx",
        signif = "data/initial/dgrp/genes_subset.xlsx",
        jlscript = "src/genes_subset_dgrp.jl"
    output:
        "data/filtered/dgrp/genes.tsv"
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
