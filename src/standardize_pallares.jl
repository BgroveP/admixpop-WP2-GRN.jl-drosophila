
# Standardize the expressions of a Pallares tissue (see standardize_write.jl for the output)
# The expressions (VOOM normalized) are columns 6+ of the GEMMA fam file; the gene
# ids are in the gene order file (one per line, same order). Individuals have the
# same id (fam column 2) in the expression and genotype data.
# The covariate file has one row per individual in fam order:
#   column 1: intercept, column 2: batch (treated as a factor),
#   columns 3+: numeric covariates (head only).
# Usage: julia standardize_pallares.jl <outdir> <geneexpression.fam> <geneorder.tsv> <genes.tsv> <covariates.tsv>
using CSV
using DataFrames
using DelimitedFiles
include(joinpath(@__DIR__, "standardize_write.jl"))

# Input
outdir, famfile, geneorderfile, genefile, covfile = ARGS

# Expressions (individuals x genes)
fam = CSV.read(famfile, DataFrame, header = false, delim = ' ', ignorerepeated = true,
               missingstring = ["NA", "-9"], types = Dict(1 => String, 2 => String))
famgenes = read_genelist(geneorderfile)
size(fam, 2) - 5 == length(famgenes) || error("Number of genes ($(length(famgenes))) does not match the number of expression columns in $(famfile) ($(size(fam, 2) - 5))")
samples = fam[:, 2]

# Listed genes, in the order of the list
genes = read_genelist(genefile)
missinggenes = setdiff(genes, famgenes)
isempty(missinggenes) || println("$(length(missinggenes)) listed genes have no expressions and are skipped")
genes = filter(in(Set(famgenes)), genes)
genecol = Dict(g => 5 + i for (i, g) in enumerate(famgenes))
expressions = Matrix(fam[:, [genecol[g] for g in genes]])

# Fixed effects: intercept + batch dummies (first level as reference) + numeric covariates
covs = readdlm(covfile)
size(covs, 1) == length(samples) || error("$(covfile) has $(size(covs, 1)) rows, but there are $(length(samples)) individuals")
batch = string.(covs[:, 2])
levels = sort(unique(batch))
batchdummies = Float64.(batch .== permutedims(levels[2:end]))
X = hcat(ones(length(samples)), batchdummies, Float64.(covs[:, 3:end]))

write_standardized(outdir, samples, samples, genes, expressions, X)
