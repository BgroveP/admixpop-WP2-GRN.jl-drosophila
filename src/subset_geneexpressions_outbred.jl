
# Extract gene expressions of an outbred tissue (body or head)
# The expressions (VOOM normalized) are stored in columns 6+ of the GEMMA fam
# file, and the gene names in a separate file (one per line, same order).
# Usage: julia subset_geneexpressions_outbred.jl <outdir> <fam> <geneorder> [cis-eQTL table]
#   If the cis-eQTL table is given, only genes with a cis-eQTL are kept.
using CSV
using DataFrames
using DelimitedFiles

# Input
outdir, famfile, genefile = ARGS[1:3]
eqtlfile = length(ARGS) >= 4 ? ARGS[4] : nothing

# Read fam file and gene order
fam = CSV.read(famfile, DataFrame, header = false, delim = ' ', ignorerepeated = true,
               missingstring = ["NA", "-9"], types = Dict(1 => String, 2 => String))
genes = split(read(genefile, String))
size(fam, 2) - 5 == length(genes) || error("Number of genes ($(length(genes))) does not match the number of expression columns in $(famfile) ($(size(fam, 2) - 5))")

# Expressions: individuals x genes
samples = fam[:, 2]
any(ismissing, Matrix(fam[:, 6:end])) && error("Missing expression values in $(famfile)")
geneexprmat = Matrix{Float64}(fam[:, 6:end])

# Optional filtering to genes with a cis-eQTL
if !isnothing(eqtlfile)
    eqtl = CSV.read(eqtlfile, DataFrame, select = ["gene"])
    keep = in.(genes, [Set(eqtl.gene)])
    println("Keeping $(sum(keep)) of $(length(genes)) genes with a cis-eQTL")
    genes = genes[keep]
    geneexprmat = geneexprmat[:, keep]
end

# Write files (individuals have the same id in the expression and genotype data)
writedlm(joinpath(outdir, "geneexpressions.csv"), geneexprmat, ',')
CSV.write(joinpath(outdir, "genes.csv"), DataFrame(gene = genes), header = false)
CSV.write(joinpath(outdir, "samples.csv"), DataFrame(sample = samples, genotype = samples), header = false)
