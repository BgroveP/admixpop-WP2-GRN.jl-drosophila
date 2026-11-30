
# List of DGRP genes used in the paper: expressed in the DGRP (Table S2A)
# and part of an estimated network (Table S5A). One gene per line, like the
# gene order files of the Pallares dataset.
# Usage: julia genelist_dgrp.jl <genelist.xlsx> <genelist_signif.xlsx> <output.tsv>
using DataFrames
using DelimitedFiles
using XLSX

# Input
genelistfile, genelistsigniffile, outfile = ARGS

# Gene list (Table S2A) and genes in the networks (Table S5A)
genelistwkbook = XLSX.readxlsx(genelistfile)["Table S2A"]["A3:I17099"]
genelistsignifwkbook = XLSX.readxlsx(genelistsigniffile)["Table S5A"]["A3:F424"]
genelist = DataFrame(gene = string.(genelistwkbook[:, 1]), inDGRP = genelistwkbook[:, 7] .== "Yes")
signif = Set(string.(genelistsignifwkbook[:, 1]))

# Keep genes expressed in the DGRP and in an estimated network
keep = genelist.inDGRP .& in.(genelist.gene, [signif])
genes = genelist.gene[keep]
println("Keeping $(length(genes)) of $(nrow(genelist)) genes")

# Write
writedlm(outfile, genes)
