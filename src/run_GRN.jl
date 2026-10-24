using DelimitedFiles
using GRN

# Get tmppath 
outdir = "results/grn"
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm("data/final/geneexpressions.csv", ',')   
M = readdlm("data/final/genotypes.csv", ',')  

@time grn(Y, M, 1500:50:2500, outpath = tmpdir, overwrite = true)

isdir(outdir) && rm(outdir, recursive = true, force = true)
mv(tmpdir, outdir, force = true)
