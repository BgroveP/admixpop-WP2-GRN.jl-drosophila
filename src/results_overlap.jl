using GRN, Graphs, GraphMakie, CairoMakie
using CSV
using DataFrames
using StatsBase
using AlgebraOfGraphics
using Makie: Point2f, Vec2f, BezierPath, MoveTo, LineTo, CurveTo, ClosePath

# read commandline arguments
dataset = length(ARGS) > 0 ? ARGS[1] : "pallares_body"

# read names of genes and markers
genes = CSV.read("data/final/$(dataset)/genes.csv", DataFrame, header = false).Column1
markers = CSV.read("data/final/$(dataset)/loci.csv", DataFrame, header = false).Column1

# N's
ngenes = length(genes)
nmarkers = length(markers)
piplimit = 1 - 0.05/(ngenes + nmarkers)

# read the gene regulatory network
#net = summarize("results/$(dataset)/grn", threshold = 0.8, genes = genes, markers = markers,
#               outfile = "results/$(dataset)/grn.tsv")
net = CSV.read("results/$(dataset)/grn.tsv", DataFrame, types = [String, String, Symbol, Float64])

# read previously estimated eQTL
prevest = CSV.read("data/initial/$(dataset)/cis_eqtl.tsv", DataFrame)
deleteat!(prevest, prevest.chr .== 5)

# ------------------------------------------------------------------
# Keep only the most significant eQTL within a 100kb window (per gene) Unless present in our GRN 
# ------------------------------------------------------------------
bprange = 100_000
netlist = (net.regulator .* net.target)[net.type .== :marker] 
sort!(prevest, :p_wald)                      # most significant first
kept_bp = Dict{String, Vector{Int}}()        # gene => positions of kept eQTLs
keep = zeros(Bool, nrow(prevest))

for (i, row) in enumerate(eachrow(prevest))
    bps = get!(kept_bp, row.gene, Int[])
    close = any(abs(row.ps - b) <= bprange for b in bps)
    keep[i] = !close | (row.rs * row.gene in netlist)
    close || push!(bps, row.ps)
end

prevest = prevest[keep, :]
println("Retained ", nrow(prevest), " eQTLs after 100kb deduplication")

# ------------------------------------------------------------------
# Build ONE graph over a single, shared node list.
# Genes/markers appearing in both networks are merged into one vertex.
# ------------------------------------------------------------------
nodes = unique(vcat(net.regulator, net.target, prevest.rs, prevest.gene))
id = Dict(name => i for (i, name) in enumerate(nodes))

gnet = SimpleGraph(length(nodes))
for (r, t, pip) in zip(net.regulator, net.target, net.pip)
    pip >= piplimit && add_edge!(gnet, id[r], id[t])
end
for (r, t) in zip(prevest.rs, prevest.gene)
    add_edge!(gnet, id[r], id[t])
end

# ------------------------------------------------------------------
# Overlap in regions: distance from prior eQTLs to nearest retained marker
# ------------------------------------------------------------------
preregs = prevest[:, [:gene, :rs]]
curregs = DataFrame(gene = net.target[(net.type .== :marker) .& (net.pip .>= piplimit)],
                   rs = net.regulator[(net.type .== :marker) .& (net.pip .>= piplimit)])

for d in (preregs, curregs)
    d.chromosome = getindex.(split.(d.rs, "_"), 1)
    d.bp = parse.(Int, getindex.(split.(d.rs, "_"), 2))
end

# Build a lookup: gene => sorted vector of bp in curregs
by_gene = Dict{String, Vector{Int}}()
for (gene, bp) in zip(curregs.gene, curregs.bp)
    push!(get!(by_gene, gene, Int[]), bp)
end
sort!.(values(by_gene))

# Function: nearest value in a sorted vector (binary search)
function nearest_bp(sorted_v::Vector{Int}, x::Int)
    isempty(sorted_v) && return missing
    i = searchsortedfirst(sorted_v, x)
    i == 1 && return sorted_v[1]
    i > length(sorted_v) && return sorted_v[end]
    return abs(sorted_v[i] - x) < abs(sorted_v[i-1] - x) ? sorted_v[i] : sorted_v[i-1]
end

preregs.closest_bp = [haskey(by_gene, gene) ? nearest_bp(by_gene[gene], bp) : missing
                      for (gene, bp) in zip(preregs.gene, preregs.bp)]
preregs.closest_rs = [ismissing(bp) ? missing :
                      chromosome * "_" * string(bp)
                      for (chromosome, bp) in zip(preregs.chromosome, preregs.closest_bp)]
preregs.dist_bp = [ismissing(c) ? missing : abs(c - b)
                   for (c, b) in zip(preregs.closest_bp, preregs.bp)]

regs = combine(groupby(preregs, :gene),
               :dist_bp => (x -> any(!ismissing, x) ? minimum(skipmissing(x)) : missing) => :min_dist)

frac_no_match = sum(ismissing.(regs.min_dist))/nrow(regs)
println("Fraction of genes with no nearby retained marker: ", frac_no_match)
subset!(regs, :min_dist => x -> .!ismissing.(x))

# Histogram of all distances
plt = data(regs) * mapping(:min_dist) * histogram(bins = 30)
save("results/$(dataset)/plots/eqtl_distance_histogram_all.png", draw(plt))

# Histogram of local distances
bplimit = 100_000
frac_far = sum(regs.min_dist .>= bplimit)/nrow(regs)
println("Fraction of local genes with nearest marker beyond $(bplimit) bp: ", frac_far)
subset!(regs, :min_dist => x -> x .< bplimit)
plt = data(regs) * mapping(:min_dist) * histogram(bins = 30)
save("results/$(dataset)/plots/eqtl_distance_histogram_local.png", draw(plt))

# ------------------------------------------------------------------
# Reverse direction: distance from retained markers to nearest prior eQTL
# ------------------------------------------------------------------
# Build a lookup: gene => sorted vector of bp in preregs
by_gene_rev = Dict{String, Vector{Int}}()
for (gene, bp) in zip(preregs.gene, preregs.bp)
    push!(get!(by_gene_rev, gene, Int[]), bp)
end
sort!.(values(by_gene_rev))

# nearest_bp is already defined; reuse it

curregs.closest_bp = [haskey(by_gene_rev, gene) ? nearest_bp(by_gene_rev[gene], bp) : missing
                      for (gene, bp) in zip(curregs.gene, curregs.bp)]
curregs.closest_rs = [ismissing(bp) ? missing :
                      chromosome * "_" * string(bp)
                      for (chromosome, bp) in zip(curregs.chromosome, curregs.closest_bp)]
curregs.dist_bp = [ismissing(c) ? missing : abs(c - b)
                   for (c, b) in zip(curregs.closest_bp, curregs.bp)]

regs_rev = combine(groupby(curregs, :gene),
                   :dist_bp => (x -> any(!ismissing, x) ? minimum(skipmissing(x)) : missing) => :min_dist)

frac_no_match_rev = sum(ismissing.(regs_rev.min_dist))/nrow(regs_rev)
println("Fraction of genes with no nearby prior eQTL: ", frac_no_match_rev)
subset!(regs_rev, :min_dist => x -> .!ismissing.(x))

# Histogram of all distances
plt = data(regs_rev) * mapping(:min_dist) * histogram(bins = 30)
save("results/$(dataset)/plots/eqtl_distance_histogram_all_rev.png", draw(plt))

# Histogram of local distances
bplimit = 100000
frac_far_rev = sum(regs_rev.min_dist .>= bplimit)/nrow(regs_rev)
println("Fraction of local genes with nearest prior eQTL beyond $(bplimit) bp: ", frac_far_rev)
subset!(regs_rev, :min_dist => x -> x .< bplimit)
plt = data(regs_rev) * mapping(:min_dist) * histogram(bins = 30)
save("results/$(dataset)/plots/eqtl_distance_histogram_local_rev.png", draw(plt))

# ------------------------------------------------------------------
# Network plots around the genes with the closest prior-eQTL distances
# ------------------------------------------------------------------
# Marker colors: in both eQTL sets = steelblue, prior only = blue, est only = red, else black
preveqtlset = Set(prevest.rs)
esteqtlset = Set(net.regulator[net.type .=== :marker])
const COLOR_BOTH    = :firebrick      # or `Makie.to_color(colorant"#009E73")`
const COLOR_PRIOR   = :orange
const COLOR_EST     = :darkcyan
const COLOR_OTHER   = :silver

function nodecolor(n; preveqtlset, esteqtlset)
    in_prior = n in preveqtlset
    in_est   = n in esteqtlset
    if in_prior && in_est
        COLOR_BOTH
    elseif in_prior
        COLOR_PRIOR
    elseif in_est
        COLOR_EST
    else
        COLOR_OTHER
    end
end

sort!(regs, :min_dist)
for i in 1:3
    node = regs.gene[i]
    println(node)
    v = id[node]
    sub, vmap = induced_subgraph(gnet, neighborhood(gnet, v, 4))
    sub_nodes = nodes[vmap]
    sub_colors = colors[vmap]

    # layout: spring layouts look better than circular for irregular neighborhoods
    lay = Spring(; iterations=1000000, C=10.0)

    fig = Figure(size=(1200, 1000))
    ax = Axis(fig[1, 1]; xautolimitmargin=(0.2, 0.2), yautolimitmargin=(0.2, 0.2))

    graphplot!(ax, sub;
        layout = lay,
        node_color = sub_colors,
        node_size = [n == node ? 40 : 25 for n in sub_nodes],   # highlight the focal gene
        node_strokecolor = :grey20, node_strokewidth = 1.5,
        edge_color = (:grey60, 0.5),                            # translucent, thin edges
        edge_width = 1.5,
        nlabels = sub_nodes,
        nlabels_fontsize = 12,
        #nlabels_align = (:bottom, :center),
        nlabels_distance = 10,                                  # push labels outside nodes
        nlabels_color = :grey10,
    )

    hidedecorations!(ax); hidespines!(ax)
    save("results/$(dataset)/plots/network_$(i)_$(node).pdf", fig; px_per_unit=2)  # crisper output
    save("results/$(dataset)/plots/network_$(i)_$(node).png", fig; px_per_unit=2)  # crisper output
    save("results/$(dataset)/plots/network_$(i)_$(node).eps", fig; px_per_unit=2)  # crisper output
end

# 


# Note
# Make histogram of pi's

# ------------------------------------------------------------------
# Reverse direction: distance from retained markers to nearest prior eQTL
# ------------------------------------------------------------------

function nearest_bp(sorted_v::Vector{Int}, x::Int)
    isempty(sorted_v) && return missing
    i = searchsortedfirst(sorted_v, x)
    i == 1 && return sorted_v[1]
    i > length(sorted_v) && return sorted_v[end]
    return abs(sorted_v[i] - x) < abs(sorted_v[i-1] - x) ? sorted_v[i] : sorted_v[i-1]
end

by_gene_rev = Dict{String, Vector{Int}}()
for (gene, bp) in zip(preregs.gene, preregs.bp)
    push!(get!(by_gene_rev, gene, Int[]), bp)
end
sort!.(values(by_gene_rev))

curregs.closest_bp = [haskey(by_gene_rev, gene) ? nearest_bp(by_gene_rev[gene], bp) : missing
                      for (gene, bp) in zip(curregs.gene, curregs.bp)]
curregs.dist_bp = [ismissing(c) ? missing : abs(c - b)
                   for (c, b) in zip(curregs.closest_bp, curregs.bp)]

println("Retained markers with a prior eQTL within 100kb: ",
        sum(.!ismissing.(curregs.dist_bp) .&
            (coalesce.(curregs.dist_bp, typemax(Int)) .<= 100_000)), " / ", nrow(curregs))

# ------------------------------------------------------------------
# Positionally shared eQTLs: (marker, gene) pairs where the marker
# is within 100kb of a prior eQTL for the same gene
# ------------------------------------------------------------------
bprange = 500_000
nearpairs = Set((rs, gene) for (rs, gene, d) in
               zip(curregs.rs, curregs.gene, coalesce.(curregs.dist_bp, typemax(Int)))
               if d <= bprange)
println("Positionally shared (marker, gene) pairs: ", length(nearpairs))

# ------------------------------------------------------------------
# Side-by-side circos: genes innermost, eQTL markers at their true bp
# positions in the middle layer, white chromosome boxes (black edge)
# just outside the markers; straight links colored by their eQTL
# marker node. Links and nodes are drawn in colour layers
# (other < prior/est only < shared), so shared ones are always on top.
# ------------------------------------------------------------------
function circos_double(curregs, preregs, net; piplimit, nodecolor, outfile, bpwin = 100_000)
    # draw order: other < prior/est only < shared
    layer(c) = c == COLOR_BOTH ? 3 : (c == COLOR_PRIOR || c == COLOR_EST) ? 2 : 1

    # ---- edges for each panel ------------------------------------
    keep = (net.type .=== :marker) .& (net.pip .>= piplimit)
    grn_links   = [(r, t) for (r, t) in zip(net.regulator[keep], net.target[keep])]
    prior_links = [(r, g) for (r, g) in zip(preregs.rs, preregs.gene)]
    link_pairs  = vcat(prior_links, grn_links)

    # ---- marker table (union of both panels) ----------------------
    all_markers = unique(vcat(preregs.rs, [r for (r, _) in grn_links]))
    mar_df = filter(:rs => in(Set(all_markers)),
                    vcat(select(preregs, [:rs, :chromosome, :bp]),
                         select(curregs, [:rs, :chromosome, :bp])))
    mar_df = unique(mar_df, :rs)

    # ---- shared links, the same rule in both panels -----------------
    # (marker, gene) is shared when the other panel links the same gene to a
    # marker on the same chromosome within `bpwin` bp
    loc = Dict(rs => (ch, bp) for (rs, ch, bp) in zip(mar_df.rs, mar_df.chromosome, mar_df.bp))
    function index_links(links)                         # (gene, chromosome) => sorted bp
        d = Dict{Any,Vector{Int}}()
        for (r, g) in links
            haskey(loc, r) || continue
            ch, bp = loc[r]
            push!(get!(d, (g, ch), Int[]), bp)
        end
        foreach(sort!, values(d))
        return d
    end
    prior_idx = index_links(prior_links)
    grn_idx   = index_links(grn_links)
    function near(idx, r, g)                            # a position within bp ± bpwin?
        haskey(loc, r) || return false
        ch, bp = loc[r]
        v = get(idx, (g, ch), nothing)
        v === nothing && return false
        i = searchsortedfirst(v, bp - bpwin)
        return i <= length(v) && v[i] <= bp + bpwin
    end

    # ---- chromosome scale: arc length ∝ bp span --------------------
    spans = combine(groupby(mar_df, :chromosome),
                    :bp => maximum => :maxbp, :bp => minimum => :minbp)
    sort!(spans, :chromosome)
    total = sum(spans.maxbp .- spans.minbp .+ 1)
    gapfrac = 0.02
    avail = 1 - gapfrac * nrow(spans)
    spans.lenfrac = avail .* (spans.maxbp .- spans.minbp .+ 1) ./ total
    spans.a0 = cumsum(spans.lenfrac) .- spans.lenfrac .+
               [gapfrac * i for i in 0:nrow(spans)-1]

    chrom_a0    = Dict(c => a for (c, a) in zip(spans.chromosome, spans.a0))
    chrom_len   = Dict(c => l for (c, l) in zip(spans.chromosome, spans.lenfrac))
    chrom_minbp = Dict(c => b for (c, b) in zip(spans.chromosome, spans.minbp))
    chrom_maxbp = Dict(c => b for (c, b) in zip(spans.chromosome, spans.maxbp))

    bp2angle(ch, bp) = begin
        span = chrom_maxbp[ch] - chrom_minbp[ch]
        t = span == 0 ? 0.5 : (bp - chrom_minbp[ch]) / span
        2π * (chrom_a0[ch] + chrom_len[ch] * clamp(t, 0, 1))
    end

    # ---- radii (outside -> inside) ----------------------------------
    RG   = 0.33                # gene dots, innermost circle
    R1   = 0.90                # eQTL marker dots, middle layer
    RING = 0.97                # chromosome boxes, just outside the markers
    BANDWIDTH = 0.10           # radial thickness of the boxes

    # ---- marker positions at true genomic coordinates --------------
    mar_angle = Dict(rs => bp2angle(ch, bp)
                     for (rs, ch, bp) in zip(mar_df.rs, mar_df.chromosome, mar_df.bp))
    mar_pos = [R1 .* Point2f(cos(mar_angle[rs]), sin(mar_angle[rs])) for rs in mar_df.rs]

    # ---- gene positions inferred from linked markers ---------------
    mdf = DataFrame(marker = first.(link_pairs), gene = last.(link_pairs))
    mdf = leftjoin(mdf, select(mar_df, [:rs, :chromosome, :bp]); on = :marker => :rs)
    dropmissing!(mdf)

    genedf = combine(groupby(mdf, [:gene, :chromosome]), :bp => median => :gpos)
    genedf = combine(groupby(genedf, :gene)) do sdf
        sdf[argmin(sdf.gpos), :]
    end

    gene_angle = Dict(g => bp2angle(ch, b)
                      for (g, ch, b) in zip(genedf.gene, genedf.chromosome, genedf.gpos))
    gene_nodes = collect(keys(gene_angle))
    gene_pos = [RG .* Point2f(cos(gene_angle[g]), sin(gene_angle[g])) for g in gene_nodes]

    # nodes in colour layers, each layer one scatter raised above the previous
    function layered_scatter!(ax, pos, cols; kw...)
        lv = layer.(cols)
        for l in 1:3
            idx = findall(==(l), lv)
            isempty(idx) && continue
            p = scatter!(ax, pos[idx]; color = cols[idx], kw...)
            translate!(p, 0, 0, l)                    # nodes: z = 1, 2, 3
        end
    end

    # ---- figure with two panels ------------------------------------
    fig = Figure(size = (2000, 1100))
    axes = [Axis(fig[1, j]; aspect = DataAspect()) for j in 1:2]
    for ax in axes
        hidedecorations!(ax); hidespines!(ax)
    end

    # title, links, shared test (against the other panel), panel colour
    panels = [("Pallares et al. (2025)", prior_links, (r, g) -> near(grn_idx, r, g),   COLOR_PRIOR),
              ("GRN.jl",                 grn_links,   (r, g) -> near(prior_idx, r, g), COLOR_EST)]
    alpha_link, linklw = 1.0, 1.5

    for j in 1:2
        ax = axes[j]
        title, links, shared, panelcol = panels[j]

        # 1) straight links (marker layer -> gene circle), in colour layers so
        #    shared (red) lines are always on top of the others
        segs    = [Point2f[] for _ in 1:3]
        segcols = [Any[] for _ in 1:3]
        for (r, g) in links
            (haskey(mar_angle, r) && haskey(gene_angle, g)) || continue
            col = if shared(r, g)
                COLOR_BOTH
            else
                c = nodecolor(r)
                c == COLOR_BOTH ? panelcol : c        # red only for shared pairs
            end
            l = layer(col)
            a = l == 3 ? min(alpha_link + 0.25, 1.0) : alpha_link
            p1 = R1 .* Point2f(cos(mar_angle[r]), sin(mar_angle[r]))
            p2 = RG .* Point2f(cos(gene_angle[g]), sin(gene_angle[g]))
            push!(segs[l], p1, p2)
            push!(segcols[l], (col, a), (col, a))     # one colour per end point
        end
        for l in 1:3
            isempty(segs[l]) && continue
            p = linesegments!(ax, segs[l]; color = segcols[l], linewidth = linklw)
            translate!(p, 0, 0, 0.1l)                 # lines: z = 0.1-0.3, below all nodes
        end

        # 2) chromosome boxes: white annular sectors with black edges
        for row in eachrow(spans)
            a0 = 2π * row.a0
            a1 = 2π * (row.a0 + row.lenfrac)
            pad = 0.004                               # visible gap between boxes
            a0, a1 = a0 + pad, a1 - pad
            rout, rin = RING + BANDWIDTH / 2, RING - BANDWIDTH / 2
            outer = [Point2f(rout * cos(a), rout * sin(a)) for a in range(a0, a1; length = 100)]
            inner = [Point2f(rin * cos(a), rin * sin(a)) for a in range(a1, a0; length = 100)]
            poly!(ax, vcat(outer, inner);
                  color = :white, strokecolor = :black, strokewidth = 1.5)

            # chromosome name inside its white box
            amid = 2π * (row.a0 + row.lenfrac / 2)
            t = text!(ax, RING .* Point2f(cos(amid), sin(amid));
                      text = string(row.chromosome), fontsize = 14, font = :bold,
                      color = :grey20, align = (:center, :center))
            translate!(t, 0, 0, 4)                    # labels above everything
        end

        # 3) gene nodes (innermost) and markers (middle layer), no labels
        gene_colors = [nodecolor(n) for n in gene_nodes]
        layered_scatter!(ax, gene_pos, gene_colors; markersize = 2,
                         strokecolor = :grey20, strokewidth = 0.5)
        mar_colors = [nodecolor(n) for n in mar_df.rs]
        layered_scatter!(ax, mar_pos, mar_colors; markersize = 2,
                         strokecolor = :grey20, strokewidth = 0.5)

        ax.title = title
        ax.titlesize = 28 
    end

    # 4) legend (node colors only)
    #for (c, lbl) in ((COLOR_PRIOR, "Only Pallares et al. (2025)"),
    #                 (COLOR_EST, "Only GRN.jl"),
    #                 (COLOR_BOTH, "Shared (≤$(bpwin ÷ 1000) kb, same gene and chromosome)"))
    #    scatter!(axes[1], [Point2f(NaN, NaN)]; color = c, markersize = 12, label = lbl)
    #end
    #axislegend(axes[1]; position = :ct, framevisible = false)

    save(outfile, fig; px_per_unit = 2)
    return fig
end

# ---- usage ------------------------------------------------------
circos_double(curregs, preregs, net;
    piplimit = piplimit,
    nodecolor = n -> nodecolor(n; preveqtlset = preveqtlset, esteqtlset = esteqtlset),
    bpwin = 500_000,                     # 500_000 if the legend's "≤500kb" is what you meant
    outfile = "results/$(dataset)/plots/circos_double.pdf")


