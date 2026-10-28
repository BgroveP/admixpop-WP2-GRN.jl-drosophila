
using CSV
using DataFrames
using DelimitedFiles
using Statistics
using XLSX

# Input
exprfile = "data/initial/gene_expression_log2.txt"
genelistfile = "data/initial/genelist.xlsx"

## Gene list
genelistwkbook = readxlsx(genelistfile)["Table S2A"]["A3:I17099"]
genelist = DataFrame(gene = genelistwkbook[:,1], location = genelistwkbook[:,5], inDGRP = genelistwkbook[:,7] .== "Yes")
tmpparts = split.(genelist.location, ":")
genelist.chromosome = getindex.(tmpparts, 1)

# Read the expressions
geneexpr = CSV.read(exprfile, DataFrame)

# Combine gene list and expressions
leftjoin!(genelist, geneexpr, on = "gene" => "GENE ID")

# Remove genes not expressed in DGRP
deleteat!(genelist, .~genelist.inDGRP)

# Remove genes on chromosomes no autosomal
okchromosomes = ["2L", "2R", "3L", "3R", "4"]
deleteat!(genelist, .~in.(genelist.chromosome, [okchromosomes]))

# Write expressions
geneexprmat = Matrix(genelist[:,5:end])'
genes = genelist[:,1]
samples = names(genelist)[5:end]
writedlm("data/final/geneexpressions.csv", geneexprmat, ',')
CSV.write("data/final/genes.csv", DataFrame(gene = genes), header = false)
CSV.write("data/final/genesamples.csv", DataFrame(sample = samples), header = false)


