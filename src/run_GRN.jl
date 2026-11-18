
using DelimitedFiles
using GRN

# Get tmppath 
outdir = "results/grn_subset"
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm("data/final/geneexpressions.csv", ',')   
M = readdlm("data/final/genotypes.csv", ',')  
X = readdlm("data/final/fixeddesignmatrix.tsv")

@time grn(Y, M, 40000:10:70000, X = X, outpath = tmpdir, overwrite = true, format=:bin)
#@time grn(outdir * "2", Y, M, 1:10:10000, X = X, outpath = tmpdir, overwrite = true)
isdir(outdir) && rm(outdir, recursive = true, force = true)
mv(tmpdir, outdir, force = true)
