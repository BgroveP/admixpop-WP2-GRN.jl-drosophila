
# Fixed effects for DGRP: sex + line + sex*line
# Usage: julia fixeddesignmatrix_dgrp.jl <output.tsv> <samples.csv>
using CSV
using DataFrames
using DelimitedFiles
using StatsModels

# Input
outfile, samplefile = ARGS

# Read sample information (sample ids like "100_F1")
samples = CSV.read(samplefile, DataFrame, header = ["sample", "genotype"], types = String)
samples.sex = replace.(getindex.(split.(samples.sample, "_"), 2), r".$" => "")
samples.line = getindex.(split.(samples.sample, "_"), 1)
samples.dummy = randn(size(samples, 1))

# Construct design matrix
X = modelmatrix(@formula(dummy ~ sex + line + sex*line), samples)
writedlm(outfile, X)
