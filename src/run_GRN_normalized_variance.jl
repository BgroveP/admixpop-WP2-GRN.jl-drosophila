
using DelimitedFiles
using GRN
using Statistics

# Get tmppath 
outdir = "results/grn_varnorm"
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm("data/final/geneexpressions.csv", ',')   
M = readdlm("data/final/genotypes.csv", ',')  
X = readdlm("data/final/fixeddesignmatrix.tsv")


# Normalize the variance for each gene
for c in eachcol(Y)
    c .= c .- mean(c)
    c .= c ./ sqrt(var(c))
end

@time grn(Y, M, 300:10:3000, X = X, outpath = tmpdir, overwrite = true, format=:bin)
isdir(outdir) && rm(outdir, recursive = true, force = true)
mv(tmpdir, outdir, force = true)
