using DelimitedFiles
using GRN

# Get tmppath 
outdir = "results/grn"
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm("data/final/geneexpressions.csv", ',')   
M = readdlm("data/final/genotypes.csv", ',')  

@time grn(Y, M, 1:1:2, outpath = outdir, overwrite = true)

mv(tmpdir, outdir, recursive = true)