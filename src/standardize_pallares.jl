
# Standardize the expressions of a Pallares tissue (body or head)
# Input:
#   fam         GEMMA fam file: column 2 = individual id, columns 6+ = expressions (VOOM normalized)
#   geneorder   gene ids of the expression columns, one per line
#   covariates  GEMMA covariate file, rows as in the fam: column 1 = intercept,
#               column 2 = batch, columns 3+ = numeric covariates (head only)
# Individuals have the same id in the expression and genotype data.
# Output (in <outdir>):
#   geneexpression.tsv  samples x genes, no header
#   genes.tsv           gene ids of the columns, one per line
#   samples.tsv         header: sample, genotype
#   covariates.tsv      header: batch, covariate1, covariate2, ...
# Usage: julia standardize_pallares.jl <outdir> <fam> <geneorder> <covariates>
using CSV
using DataFrames
using DelimitedFiles

# Input
outdir, famfile, geneorderfile, covfile = ARGS

# Expressions
fam = CSV.read(famfile, DataFrame, header = false, delim = ' ', ignorerepeated = true,
               missingstring = ["NA", "-9"], types = Dict(1 => String, 2 => String))
genes = filter(!isempty, strip.(readlines(geneorderfile)))
size(fam, 2) - 5 == length(genes) || error("Number of genes ($(length(genes))) does not match the number of expression columns in $(famfile) ($(size(fam, 2) - 5))")
samples = fam[:, 2]
expressions = Matrix(fam[:, 6:end])
any(ismissing, expressions) && error("Missing expression values in $(famfile)")

# Covariates (the intercept column is dropped)
covs = readdlm(covfile, String)
size(covs, 1) == length(samples) || error("$(covfile) has $(size(covs, 1)) rows, but there are $(length(samples)) individuals")
covariates = DataFrame(batch = covs[:, 2])
for j in 3:size(covs, 2)
    covariates[!, "covariate$(j - 2)"] = parse.(Float64, covs[:, j])
end

# Write
writedlm(joinpath(outdir, "geneexpression.tsv"), Float64.(expressions), '\t')
writedlm(joinpath(outdir, "genes.tsv"), genes)
CSV.write(joinpath(outdir, "samples.tsv"), DataFrame(sample = samples, genotype = samples), delim = '\t')
CSV.write(joinpath(outdir, "covariates.tsv"), covariates, delim = '\t')
println("Wrote $(length(samples)) samples and $(length(genes)) genes to $(outdir)")
