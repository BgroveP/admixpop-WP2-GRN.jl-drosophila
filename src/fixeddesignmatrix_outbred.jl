
# Fixed effects for an outbred tissue, from the GEMMA covariate file
# The covariate file has one row per individual in fam-file order:
#   column 1: intercept, column 2: batch (fam FID; treated as a factor),
#   columns 3+: numeric covariates (head only).
# Usage: julia fixeddesignmatrix_outbred.jl <output.tsv> <samples.csv> <covariates>
using CSV
using DataFrames
using DelimitedFiles

# Input
outfile, samplefile, covfile = ARGS

samples = CSV.read(samplefile, DataFrame, header = ["sample", "genotype"], types = String)
covs = readdlm(covfile)
size(covs, 1) == size(samples, 1) || error("$(covfile) has $(size(covs, 1)) rows, but there are $(size(samples, 1)) samples")

# Intercept + batch dummies (first level as reference) + numeric covariates
batch = string.(covs[:, 2])
levels = sort(unique(batch))
batchdummies = Float64.(batch .== permutedims(levels[2:end]))
X = hcat(ones(size(covs, 1)), batchdummies, Float64.(covs[:, 3:end]))

writedlm(outfile, X)
