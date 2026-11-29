
# Subset DGRP gene expressions to genes in the networks of the paper
# Usage: julia subset_geneexpressions_dgrp.jl <outdir> <expression.txt> <genelist.xlsx> <genelist_signif.xlsx>
using CSV
using DataFrames
using DelimitedFiles
using Statistics
using XLSX

# Input
outdir, exprfile, genelistfile, genelistsigniffile = ARGS

## Gene list
genelistwkbook = readxlsx(genelistfile)["Table S2A"]["A3:I17099"]
genelistsignifwkbook = readxlsx(genelistsigniffile)["Table S5A"]["A3:F424"]
genelist = DataFrame(gene = genelistwkbook[:,1], location = genelistwkbook[:,5], inDGRP = genelistwkbook[:,7] .== "Yes")
genelistsignif = DataFrame(gene = genelistsignifwkbook[:,1], network = genelistsignifwkbook[:,2])
tmpparts = split.(genelist.location, ":")
genelist.chromosome = getindex.(tmpparts, 1)

# Combine
leftjoin!(genelist, genelistsignif, on = :gene)

# Read the expressions
geneexpr = CSV.read(exprfile, DataFrame)

# Combine gene list and expressions
leftjoin!(genelist, geneexpr, on = "gene" => "GENE ID")

# Remove genes not expressed in DGRP
deleteat!(genelist, .~genelist.inDGRP)

# Remove genes not in an estimate network
deleteat!(genelist, ismissing.(genelist.network))

# Remove genes on chromosomes no autosomal
#okchromosomes = ["2L", "2R", "3L", "3R", "4"]
#deleteat!(genelist, .~in.(genelist.chromosome, [okchromosomes]))

# Write expressions
geneexprmat = Matrix(genelist[:,6:end])'
genes = genelist[:,1]
samples = names(genelist)[6:end]                              # e.g. "100_F1"
genotypeids = "line_" .* getindex.(split.(samples, "_"), 1)   # e.g. "line_100"
writedlm(joinpath(outdir, "geneexpressions.csv"), geneexprmat, ',')
CSV.write(joinpath(outdir, "genes.csv"), DataFrame(gene = genes), header = false)
CSV.write(joinpath(outdir, "samples.csv"), DataFrame(sample = samples, genotype = genotypeids), header = false)
CSV.write(joinpath(outdir, "geneinfo.csv"), genelist[:,1:5], header = true)
