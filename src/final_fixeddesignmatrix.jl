


# 
using CSV
using DataFrames
using DelimitedFiles
using StatsModels

# Input
samplefile = "data/final/genesamples.csv"

# Read sample information
samples = CSV.read(samplefile, DataFrame, header = ["sample"])
samples.sex = replace.(getindex.(split.(samples.sample, "_"), 2), r".$" => "")
samples.line = getindex.(split.(samples.sample, "_"), 1)
samples.dummy = randn(size(samples, 1))

# Construct design matrix
X = modelmatrix(@formula(dummy ~ sex + line + sex*line), samples)
writedlm("data/final/fixeddesignmatrix.tsv", X)