# Genomic positions of the genes of a dataset, from a FlyBase gene map table.
# Genes are matched on their FlyBase id (primary_FBid), else on their symbol
# (current_symbol). Positions are taken from sequence_loc (<arm>:<start>..<end>(<strand>)),
# only for D. melanogaster genes on the chromosome arms in `arms`.
# Input:
#   genes              gene ids, one per line (data/standardized/{dataset}/genes.tsv)
#   gene_map_table     FlyBase gene_map_table_fb_<release>.tsv; header lines start with ##,
#                      the last of them names the columns (older releases have no
#                      organism_abbreviation column)
# Output (tab-separated, header: gene, symbol, chromosome, start, end, mid), one row per
# gene with a position; genes without one are reported and left out.
# Usage: julia gene_positions.jl <genes.tsv> <gene_map_table.tsv> <output.tsv>
using CSV
using DataFrames

# Input
genesfile, tablefile, outfile = ARGS
arms = Set(["2L", "2R", "3L", "3R", "4", "X", "Y"])

# Gene map table: column names from the last ## line, D. melanogaster rows only
lines = readlines(tablefile)
header = split(lstrip(last(filter(l -> startswith(l, "##") && occursin("primary_FBid", l), lines)), '#'), '\t')
col = Dict(name => i for (i, name) in enumerate(header))
rows = [split(l, '\t') for l in lines if !isempty(l) && !startswith(l, "#")]
haskey(col, "organism_abbreviation") && filter!(r -> r[col["organism_abbreviation"]] == "Dmel", rows)
byid = Dict{String,NTuple{4,Any}}()
bysymbol = Dict{String,NTuple{4,Any}}()
for r in rows
    length(r) >= col["sequence_loc"] || continue
    m = match(r"^([^:]+):(\d+)\.\.(\d+)", r[col["sequence_loc"]])
    (m === nothing || !(m[1] in arms)) && continue
    entry = (String(r[col["current_symbol"]]), String(m[1]), parse(Int, m[2]), parse(Int, m[3]))
    byid[r[col["primary_FBid"]]] = entry
    bysymbol[r[col["current_symbol"]]] = entry
end

# Positions of the genes
genes = String.(strip.(filter(!isempty, readlines(genesfile))))
out = DataFrame(gene = String[], symbol = String[], chromosome = String[], start = Int[], stop = Int[])
missinggenes = String[]
for g in genes
    entry = get(byid, g, get(bysymbol, g, nothing))
    entry === nothing ? push!(missinggenes, g) : push!(out, (g, entry...))
end
rename!(out, :stop => :end)
out.mid = (out.start .+ out[:, :end]) .÷ 2

# Write
CSV.write(outfile, out, delim = '\t')
println("Positions for $(nrow(out)) of $(length(genes)) genes")
isempty(missinggenes) || println("No position for $(length(missinggenes)) genes, e.g. ",
                                 join(first(missinggenes, 10), ", "))
