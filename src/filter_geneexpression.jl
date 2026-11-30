
# Filter gene expressions: keep the genes in the gene subset, and remove genes
# that are too highly correlated with another gene. The genes are visited in
# column order; a gene is kept if its |correlation| with every gene kept so far
# is below the threshold.
# Usage: julia filter_geneexpression.jl <geneexpression.tsv> <genes.tsv> <genes_subset.tsv> <max |r|> <outdir>
#   geneexpression.tsv: samples x genes, no header; genes.tsv: gene id of each column
# Output (in <outdir>): geneexpression.tsv (samples x kept genes, no header), genes.tsv
using DelimitedFiles
using Statistics

function filter_geneexpression(exprfile, genefile, subsetfile, maxcor, outdir)
    Y = readdlm(exprfile, '\t', Float64)
    genes = filter(!isempty, strip.(readlines(genefile)))
    size(Y, 2) == length(genes) || error("$(exprfile) has $(size(Y, 2)) columns, but $(genefile) has $(length(genes)) genes")

    # Genes in the subset
    subset = Set(filter(!isempty, strip.(readlines(subsetfile))))
    insubset = findall(in(subset), genes)
    println("$(length(insubset)) of $(length(genes)) genes are in the gene subset ($(length(subset)) listed)")

    # Genes without variation cannot be correlated
    variable = filter(j -> std(view(Y, :, j)) > 0, insubset)
    length(variable) < length(insubset) && println("Removing $(length(insubset) - length(variable)) genes without variation")

    # Greedy removal of highly correlated genes
    R = abs.(cor(Y[:, variable]))
    kept = Int[]
    for i in eachindex(variable)
        if all(R[i, k] < maxcor for k in kept)
            push!(kept, i)
        end
    end
    keep = variable[kept]
    println("Keeping $(length(keep)) genes (|r| < $maxcor between all pairs)")

    writedlm(joinpath(outdir, "geneexpression.tsv"), Y[:, keep], '\t')
    writedlm(joinpath(outdir, "genes.tsv"), genes[keep])
end

exprfile, genefile, subsetfile, maxcor, outdir = ARGS
filter_geneexpression(exprfile, genefile, subsetfile, parse(Float64, maxcor), outdir)
