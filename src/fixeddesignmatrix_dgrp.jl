
# Fixed-effect design matrix for DGRP: intercept + sex
# No line effect: all samples of a line have the same genotypes, so a fixed line
# effect would absorb everything the markers could explain (the marker effects
# would not be identifiable).
# Usage: julia fixeddesignmatrix_dgrp.jl <covariates.tsv> <output.csv>
#   covariates.tsv: header: sex, line (rows as the samples)
using CSV
using DataFrames
using DelimitedFiles
using StatsModels

# Input
covfile, outfile = ARGS
covs = CSV.read(covfile, DataFrame, types = String)
covs.dummy = zeros(nrow(covs))

# Design matrix (the intercept must be explicit: modelmatrix does not add one)
X = modelmatrix(@formula(dummy ~ 1 + sex), covs)

writedlm(outfile, X, ',')
println("Wrote a $(size(X, 1)) x $(size(X, 2)) design matrix")
