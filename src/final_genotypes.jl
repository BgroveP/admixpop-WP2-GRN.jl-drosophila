# Load packages
using CSV
using DataFrames
using DelimitedFiles
using Statistics
using XLSX

# Input
genofile = "data/pruned/genotypes.raw"
genesamplefile = "data/final/genesamples.csv"
genefile  = "data/final/genes.csv"

# Read the genotypes 
genotypes = CSV.read(genofile, DataFrame, types = Int, drop = 1:6)
genosamples = CSV.read(genofile, DataFrame, select = 1:2)

# Read the gene expression samples
genesamples = CSV.read(genesamplefile, DataFrame, header = false)
exprsamples = "line_" .* getindex.(split.(genesamples[!,1], "_"), 1)

# Make sure that all lines with expressions have genotypes
all(in.(exprsamples, [genosamples.IID])) || error("Not all lines with gene expression has genotype")

# Create genotyperow vector
genoroworder = zeros(Int, size(exprsamples))
for i in axes(exprsamples, 1)
        genoroworder[i] = findfirst(genosamples.IID .== exprsamples[i])
end

# Write files
CSV.write("data/final/genotypes.csv", genotypes[genoroworder,:], header = false)
