
# Standardize the DGRP expressions (see standardize_write.jl for the output)
# Samples are named <line>_<sex><replicate>, e.g. "100_F1"; the genotype id is "line_<line>".
# Fixed effects: sex + line + sex*line
# Usage: julia standardize_dgrp.jl <outdir> <geneexpression.txt> <genes.tsv>
using CSV
using DataFrames
using StatsModels
include(joinpath(@__DIR__, "standardize_write.jl"))

# Input
outdir, exprfile, genefile = ARGS

# Expressions (genes x samples) of the listed genes, in the order of the list
expr = CSV.read(exprfile, DataFrame)
rename!(expr, 1 => :gene)
genes = read_genelist(genefile)
missinggenes = setdiff(genes, expr.gene)
isempty(missinggenes) || println("$(length(missinggenes)) listed genes have no expressions and are skipped")
genes = filter(in(Set(expr.gene)), genes)
generow = Dict(g => i for (i, g) in enumerate(expr.gene))
expressions = permutedims(Matrix(expr[[generow[g] for g in genes], 2:end]))

# Samples
samples = names(expr)[2:end]
parts = split.(samples, "_")
lines = String.(getindex.(parts, 1))
genotypes = "line_" .* lines
sexes = replace.(getindex.(parts, 2), r".$" => "")

# Fixed effects (the intercept must be explicit: modelmatrix does not add one)
design = DataFrame(dummy = zeros(length(samples)), sex = sexes, line = lines)
X = modelmatrix(@formula(dummy ~ 1 + sex + line + sex & line), design)

write_standardized(outdir, samples, genotypes, genes, expressions, X)
