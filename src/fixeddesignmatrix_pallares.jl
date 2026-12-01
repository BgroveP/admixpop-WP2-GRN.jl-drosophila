
# Fixed-effect design matrix for a Pallares tissue:
# intercept + batch (factor, first level as reference) + numeric covariates (head only)
# Usage: julia fixeddesignmatrix_pallares.jl <covariates.tsv> <output.csv>
#   covariates.tsv: header: batch, covariate1, covariate2, ... (rows as the samples)
using CSV
using DataFrames
using DelimitedFiles

# Input
covfile, outfile = ARGS
covs = CSV.read(covfile, DataFrame, types = Dict(:batch => String))

# Intercept + batch dummies + numeric covariates
batch = covs.batch
levels = sort(unique(batch))
batchdummies = Float64.(batch .== permutedims(levels[2:end]))
numericnames = setdiff(names(covs), ["batch"])
numeric = isempty(numericnames) ? zeros(nrow(covs), 0) : Matrix{Float64}(covs[:, numericnames])
X = hcat(ones(nrow(covs)), batchdummies, numeric)

writedlm(outfile, X, ',')
println("Wrote a $(size(X, 1)) x $(size(X, 2)) design matrix ($(length(levels)) batches, $(size(numeric, 2)) numeric covariates)")
