using DelimitedFiles
using GRN

# Get tmppath 
outdir = "results/grn"
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm("data/final/geneexpressions.csv", ',')   
M = readdlm("data/final/genotypes.csv", ',')  
X = readdlm("data/final/fixeddesignmatrix.tsv")
@time grn(Y, M, 25000:10:30000, X = X, outpath = tmpdir, overwrite = true, format=:bin)
# /tmp/6669953/jl_4vavOt8rEN/results/grn
isdir(outdir) && rm(outdir, recursive = true, force = true)
mv(tmpdir, outdir, force = true)
