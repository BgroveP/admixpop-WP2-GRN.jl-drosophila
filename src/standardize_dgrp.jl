
# Standardize the DGRP expressions
# Input: GEO table (genes x samples, first column "GENE ID"); samples are named
# <line>_<sex><replicate>, e.g. "100_F1", and the genotype id is "line_<line>".
# Output (in <outdir>):
#   geneexpression.tsv  samples x genes, no header
#   genes.tsv           gene ids of the columns, one per line
#   samples.tsv         header: sample, genotype
#   covariates.tsv      header: sex, line
# Usage: julia standardize_dgrp.jl <outdir> <geneexpression.txt>
using CSV
using DataFrames
using DelimitedFiles

# Input
outdir, exprfile = ARGS

# Expressions
expr = CSV.read(exprfile, DataFrame)
genes = string.(expr[:, 1])
samples = names(expr)[2:end]
expressions = permutedims(Matrix(expr[:, 2:end]))
any(ismissing, expressions) && error("Missing expression values in $(exprfile)")

# Samples and covariates
parts = split.(samples, "_")
lines = String.(getindex.(parts, 1))
sexes = replace.(getindex.(parts, 2), r".$" => "")
genotypes = "line_" .* lines

# Write
writedlm(joinpath(outdir, "geneexpression.tsv"), expressions, '\t')
writedlm(joinpath(outdir, "genes.tsv"), genes)
CSV.write(joinpath(outdir, "samples.tsv"), DataFrame(sample = samples, genotype = genotypes), delim = '\t')
CSV.write(joinpath(outdir, "covariates.tsv"), DataFrame(sex = sexes, line = lines), delim = '\t')
println("Wrote $(length(samples)) samples and $(length(genes)) genes to $(outdir)")
