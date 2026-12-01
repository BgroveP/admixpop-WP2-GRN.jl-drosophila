
# Run GRN for one dataset
# Usage: julia run_GRN.jl <datadir> <outdir> <iterations: start:step:stop>
using DelimitedFiles
using GRN

# Input
datadir, outdir, iterationstring = ARGS
iterations = range(parse.(Int, split(iterationstring, ":"))...)
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm(joinpath(datadir, "geneexpressions.csv"), ',')
M = readdlm(joinpath(datadir, "genotypes.csv"), ',')
X = readdlm(joinpath(datadir, "fixeddesignmatrix.csv"), ',')

@time grn(Y, M, iterations, X = X, outpath = tmpdir, overwrite = true, format=:bin)
isdir(outdir) && rm(outdir, recursive = true, force = true)
mv(tmpdir, outdir, force = true)
