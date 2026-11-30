
# Writes the standardized files of a dataset (shared by the standardize_*.jl scripts)
#   geneexpression.tsv     samples x genes; header: sample, gene ids
#   samples.tsv            header: sample, genotype (genotype = IID in the genotype data)
#   fixeddesignmatrix.tsv  fixed-effect design matrix, rows as in samples.tsv, no header
#   genotypes.keep         genotype ids with expressions (for plink --keep)
using CSV
using DataFrames
using DelimitedFiles

function write_standardized(outdir, samples, genotypes, genes, expressions, X)
    n = length(samples)
    size(expressions) == (n, length(genes)) || error("Expression matrix is $(size(expressions)), expected $((n, length(genes)))")
    size(X, 1) == n || error("Design matrix has $(size(X, 1)) rows, expected $n")
    any(ismissing, expressions) && error("Missing expression values")
    allunique(samples) || error("Sample ids are not unique")

    expr = DataFrame(Float64.(expressions), string.(genes))
    insertcols!(expr, 1, :sample => samples)
    CSV.write(joinpath(outdir, "geneexpression.tsv"), expr, delim = '\t')
    CSV.write(joinpath(outdir, "samples.tsv"), DataFrame(sample = samples, genotype = genotypes), delim = '\t')
    writedlm(joinpath(outdir, "fixeddesignmatrix.tsv"), X)
    writedlm(joinpath(outdir, "genotypes.keep"), unique(genotypes))
    println("Wrote $n samples, $(length(unique(genotypes))) genotypes and $(length(genes)) genes to $outdir")
end

# Gene list: one gene per line
read_genelist(file) = filter(!isempty, strip.(readlines(file)))
