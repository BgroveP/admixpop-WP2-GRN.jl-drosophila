# Results of a GRN.jl run of a dataset
# 1. Convergence diagnostics, for the residual variances (Rvar) and the inclusion
#    probabilities of gene-gene (Gpi) and marker-gene (Qpi) effects, one value per gene:
#      ess_histograms.png              ESS per gene (vertical line: number of stored iterations)
#      ess_scatter.png                 ESS of Gpi and Qpi against the ESS of Rvar
#      pi_densities.png                posterior mean of Gpi and Qpi per gene
#      (trace plots, commented out: {par}trace{,_worst,_normalized,_normalized_worst}.png)
# 2. The network (results/{dataset}/grn.tsv: regulator, target, type, pip) and Circos plots,
#    genes at their FlyBase position (data/annotation/{dataset}/gene_positions.tsv):
#      circos_genes.png/.pdf           gene-gene effects
#      circos_grn.png/.pdf             gene-gene and marker-gene effects on one ring
#    and the number of cis- and trans-eQTL (cis: within 100 kb of the gene) in
#    results/{dataset}/cis_trans_eqtl.tsv
# 3. Only when previously estimated eQTL exist (data/standardized/{dataset}/eqtl.tsv, the
#    cis- and trans-eQTL of the Pallares datasets): overlap of the marker-gene effects
#    with those eQTL
#      eqtl_distance_histogram_{all,local}{,_rev}.png
#      network_{i}_{gene}.{pdf,png,eps}
#      circos_double.pdf/.png
#    and the number of shared eQTL in results/{dataset}/shared_eqtl.tsv
# Usage: julia results.jl <dataset> <iterations: start:step:stop> [<grn folder>]
#   <grn folder>: the GRN.jl output folder in results/{dataset}/, default grn. Results of
#   grn are written to results/{dataset}/ (as above); those of another folder, e.g.
#   grn_nogenegene, to results/{dataset}/{grn folder}_results/ (plots/, grn.tsv, ...).
using AlgebraOfGraphics
using CairoMakie
using CSV
using DataFrames
using GraphMakie
using Graphs
using GRN
using NetworkLayout
using StatsBase
using Makie: Point2f

# ==================================================================
# Plot style, shared by all plots
# ==================================================================
# One colour per entity, the same in every plot (categorical slots checked for
# colour-vision deficiency): genes and gene-gene effects blue, markers and
# marker-gene (GRN.jl eQTL) effects orange, Pallares et al. eQTL aqua, shared eQTL
# violet; the residual variance and everything else neutral.
COL = (gene = "#257de0", marker = "#f47230", prior = "#00b894", shared = "#6a4ce2",
       rvar = "#666666", other = "#c8c8c8")
INK, INK2, GRIDCOL = "#191919", "#666666", "#ebebeb"   # text, secondary text and lines, grid
PIPRAMP = cgrad(["#84b9f3", "#257de0", "#1757ac", "#0e3d7e"])   # pip of gene-gene effects
SIZE = (single = (700, 450), tall = (700, 650), wide = (1000, 420),
        circos = (1000, 900), double = (1700, 900), network = (1000, 900))

# The figures are viewed about 12 cm (340 pt) wide, so text is scaled with the figure
# width to TEXTPT at that width; legend symbols are scaled with the text.
PRINTWIDTH, TEXTPT = 340, 9
fs(size) = round(Int, TEXTPT * size[1] / PRINTWIDTH)        # base font size of a figure
FIG(size) = (size = size, fontsize = fs(size))               # Figure / draw(figure = ...) settings
LEG(size) = (patchsize = (1.6fs(size), fs(size)), rowgap = 0.3fs(size))   # Legend settings

set_aog_theme!()
update_theme!(fontsize = 14, textcolor = INK,
              Axis = (titlefont = :bold, titlecolor = INK,
                      xgridcolor = GRIDCOL, ygridcolor = GRIDCOL,
                      xtickcolor = INK2, ytickcolor = INK2,
                      xticklabelcolor = INK2, yticklabelcolor = INK2,
                      leftspinecolor = INK2, bottomspinecolor = INK2),
              Legend = (framevisible = false,),
              Colorbar = (ticklabelcolor = INK2, tickcolor = INK2, spinewidth = 0))

# Save a figure in plotdir as each of `exts`
savefig(name, fig; exts = ("png",)) =
    foreach(ext -> save(joinpath(plotdir, "$(name).$(ext)"), fig; px_per_unit = 2), exts)

# Input
length(ARGS) in (2, 3) && occursin(r"^\d+:\d+:\d+$", ARGS[2]) ||
    error("Usage: julia results.jl <dataset> <iterations: start:step:stop> [<grn folder>], e.g. results.jl pallares_body 1000:10:70000 grn_nogenegene (got: $(join(ARGS, ' ')))")
dataset, iterationstring = ARGS[1:2]
grnname = length(ARGS) == 3 ? ARGS[3] : "grn"
start, step, stop = parse.(Int, split(iterationstring, ":"))
iterations = start:step:stop   # the stored iterations of the chain
nworst = 10

# Directories
grndir = "results/$(dataset)/$(grnname)"
isdir(grndir) || error("No GRN.jl output folder $(grndir)")
resultdir = grnname == "grn" ? "results/$(dataset)" : "results/$(dataset)/$(grnname)_results"
plotdir = joinpath(resultdir, "plots")
println("Results of $(grndir) in $(resultdir)")
finaldir = "data/final/$(dataset)"
mkpath(plotdir)

# ==================================================================
# 1. Convergence diagnostics
# ==================================================================
paths = (Rvar = joinpath(grndir, "base_residual_variance.bin.gz"),
         Gpi = joinpath(grndir, "G_pi.bin.gz"),
         Qpi = joinpath(grndir, "Q_pi.bin.gz"))

# Posterior means and ESS
niter = preliminary_posterior(paths.Rvar).iterations
means = map(p -> preliminary_posterior(p).mean, paths)
ngenes = length(means.Rvar)
esss = map(p -> ess(p, 1:ngenes), paths)
println("$(ngenes) genes, $(niter) stored iterations")
for (par, e) in pairs(esss)
    println("ESS $(par): min $(round(minimum(e), digits = 1)), median $(round(median(e), digits = 1)), max $(round(maximum(e), digits = 1))")
end

# ESS histograms
essdf = DataFrame(gene = 1:ngenes, Rvar = esss.Rvar, Gpi = esss.Gpi, Qpi = esss.Qpi)
esslong = stack(essdf, [:Rvar, :Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
maxess = stack(DataFrame(Rvar = niter, Gpi = niter, Qpi = niter), [:Rvar, :Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
PARCOL = (; palette = ["Rvar" => COL.rvar, "Gpi" => COL.gene, "Qpi" => COL.marker])
plt = data(esslong) * mapping(:ess => "effective sample size", row = :parameter, color = :parameter) *
      histogram(bins = range(0, niter, length = 50), normalization = :pdf) +
      data(maxess) * mapping(:ess, row = :parameter) * visual(VLines, color = INK2, linestyle = :dash)
savefig("ess_histograms", draw(plt, scales(Color = PARCOL); legend = (show = false,),
                               axis = (ylabel = "density",), figure = FIG(SIZE.tall)))

# Densities of the posterior mean inclusion probabilities, in one panel
for (par, m) in pairs((Gpi = means.Gpi, Qpi = means.Qpi))
    println("$(par): min $(round(minimum(m), digits = 4)), median $(round(median(m), digits = 4)), max $(round(maximum(m), digits = 4))")
end
pidf = DataFrame("Gene-gene" => means.Gpi, "Marker-gene" => means.Qpi)
pilong = stack(pidf, ["Gene-gene", "Marker-gene"], variable_name = :effect, value_name = :pi)
plt = data(pilong) * mapping(:pi => "posterior mean of π", color = :effect => "") *
      AlgebraOfGraphics.density()
savefig("pi_densities", draw(plt, scales(Color = (; palette = ["Gene-gene" => COL.gene, "Marker-gene" => COL.marker])),
                             axis = (ylabel = "density",), legend = LEG(SIZE.single), figure = FIG(SIZE.single)))

# ESS of Gpi and Qpi against the ESS of Rvar, with the mean in bins of 10
esslong2 = stack(essdf, [:Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
esslong2.g = round.(esslong2.Rvar ./ 10) .* 10
esslong2sum = combine(groupby(esslong2, [:g, :parameter]), :ess => mean => :ess)
plt = data(esslong2) * mapping(:Rvar => "effective sample size of Rvar", :ess => "effective sample size",
                               col = :parameter, color = :parameter) * visual(Scatter, markersize = 5, alpha = 0.5) +
      data(esslong2sum) * mapping(:g, :ess, col = :parameter) * visual(Lines, color = INK, linewidth = 2)
savefig("ess_scatter", draw(plt, scales(Color = PARCOL); legend = (show = false,), figure = FIG(SIZE.wide)))

# Trace plots of a parameter: all genes and the genes with the lowest ESS
function traceplots(traces::Matrix{Float64}, e::Vector{Float64}, name::String)
    iters = collect(iterations[1:size(traces, 1)])
    df = DataFrame(traces, :auto)
    df.iteration = iters
    plt = data(stack(df, Not(:iteration))) * mapping(:iteration, :value, group = :variable) * visual(Lines, color = (INK2, 0.3))
    savefig(name, draw(plt; figure = FIG(SIZE.wide)))

    worst = sortperm(e)[1:min(nworst, length(e))]
    dfworst = DataFrame(traces[:, worst], "gene " .* string.(worst))
    dfworst.iteration = iters
    plt = data(stack(dfworst, Not(:iteration))) * mapping(:iteration, :value, color = :variable => "") * visual(Lines)
    savefig("$(name)_worst", draw(plt; legend = LEG(SIZE.wide), figure = FIG(SIZE.wide)))
end

# Trace plots, switched off
# for par in (:Rvar, :Gpi, :Qpi)
#     traces = read_output(paths[par])
#     length(iterations) >= size(traces, 1) || error("$(paths[par]) has $(size(traces, 1)) iterations, but the chain $(iterationstring) stores $(length(iterations))")
#     traceplots(traces, esss[par], "$(par)trace")
#     traceplots(traces ./ permutedims(means[par]), esss[par], "$(par)trace_normalized")
# end

# ==================================================================
# 2. The network and the gene-gene Circos plot
# ==================================================================
# Names of genes and markers (markers are named <chromosome>_<bp>[_...])
genes = CSV.read(joinpath(finaldir, "genes.csv"), DataFrame, header = false).Column1
markers = CSV.read(joinpath(finaldir, "loci.csv"), DataFrame, header = false).Column1
nmarkers = length(markers)
# Significance limits on the pip, Bonferroni-like per effect type: 1 - 0.05/n
piplimit = (gene = 1 - 0.05 / ngenes, marker = 1 - 0.05 / nmarkers)
markerchromosome(rs) = String(split(rs, "_")[1])
markerbp(rs) = parse(Int, split(rs, "_")[2])

# The network: all effects with a posterior inclusion probability >= 0.8. Rebuilt from
# the GRN.jl output when grn.tsv is missing or older than any file in grndir (so a
# grn.tsv of an earlier GRN.jl run is never used)
netfile = joinpath(resultdir, "grn.tsv")
grnmtime = maximum(mtime(joinpath(grndir, f)) for f in readdir(grndir))
if !isfile(netfile) || mtime(netfile) < grnmtime
    println("Building $(netfile) from $(grndir)")
    rm(netfile, force = true)
    summarize(grndir, threshold = 0.8, genes = genes, markers = markers, outfile = netfile)
else
    println("Using $(netfile): newer than the files in $(grndir)")
end
net = CSV.read(netfile, DataFrame, types = [String, String, Symbol, Float64])

# Previously estimated cis- and trans-eQTL (Pallares datasets only; column type: cis or
# trans; rule combine_eqtl_pallares)
eqtlfile = "data/standardized/$(dataset)/eqtl.tsv"
haseqtl = isfile(eqtlfile)
if haseqtl
    prevest = CSV.read(eqtlfile, DataFrame, types = Dict(:rs => String, :gene => String, :type => String))
    println("Prior eQTL: ", count(==("cis"), prevest.type), " cis and ", count(==("trans"), prevest.type), " trans")
end

# Gene positions from FlyBase (src/gene_positions.jl): gene => (chromosome, midpoint)
posfile = "data/annotation/$(dataset)/gene_positions.tsv"
genepositions = Dict{String,Tuple{String,Int}}()
if isfile(posfile)
    gp = CSV.read(posfile, DataFrame, types = Dict(:gene => String, :chromosome => String))
    genepositions = Dict(g => (c, m) for (g, c, m) in zip(gp.gene, gp.chromosome, gp.mid))
end
println("FlyBase positions for $(length(genepositions)) of $(ngenes) genes")

# The Circos plots show only genes with a FlyBase position on an autosome: genes on
# another chromosome (X, Y, mitochondrion) or without a FlyBase position are left out,
# with their effects
AUTOSOMES = Set(["2L", "2R", "3L", "3R", "4", "X"])
autosomal(g) = haskey(genepositions, g) && genepositions[g][1] in AUTOSOMES
println("Genes left out of the Circos plots (no FlyBase position on an autosome): ",
        count(!autosomal, genes), " of ", length(genes))

# Check of the genome build: prior cis-eQTL should lie close to their gene. Median
# distances of several Mb (on 2R and 3R, ~4 Mb between genome releases 5 and 6) mean
# that the FlyBase release in config.yaml does not match the genotypes.
if haseqtl && !isempty(genepositions)
    cis = prevest[prevest.type .== "cis", :]
    d = DataFrame(chromosome = markerchromosome.(cis.rs), bp = markerbp.(cis.rs), gene = cis.gene)
    filter!(r -> haskey(genepositions, r.gene) && genepositions[r.gene][1] == r.chromosome, d)
    d.dist = abs.(d.bp .- [genepositions[g][2] for g in d.gene])
    println("Median distance (kb) of the prior cis-eQTL to their gene (genome build check):")
    for g in groupby(sort(d, :chromosome), :chromosome)
        println("  ", rpad(first(g.chromosome), 4), round(median(g.dist) / 1000, digits = 1), " (n = $(nrow(g)))")
    end
end

# cis- and trans-eQTL of GRN.jl: a marker-gene effect is
#   cis              marker on the gene's chromosome arm, within cisrange bp of the gene
#                    body (FlyBase start..end)
#   trans_same       other markers on the same chromosome arm (2L and 2R count as different)
#   trans_cross      markers on another chromosome
#   unplaced         gene without a FlyBase position
cisrange = 100_000
genebody = isfile(posfile) ?
    Dict(g => (c, s, e) for (g, c, s, e) in zip(gp.gene, gp.chromosome, gp.start, gp[!, :end])) :
    Dict{String,Tuple{String,Int,Int}}()
function eqtlclass(rs, gene)
    haskey(genebody, gene) || return :unplaced
    c, s, e = genebody[gene]
    mc, bp = markerchromosome(rs), markerbp(rs)
    mc == c && s - cisrange <= bp <= e + cisrange && return :cis
    mc == c ? :trans_same : :trans_cross
end
EQTLCLASSES = (:cis, :trans_same, :trans_cross, :unplaced)
println("GRN.jl eQTL (cis: within $(cisrange) bp of the gene body; trans: same or other chromosome arm)")
println("  ", rpad("", 20), join(lpad.(string.(EQTLCLASSES), 12)), "   (number of genes with one)")
# Also written to results/{dataset}/cis_trans_eqtl.tsv: minpip, class, n_eqtl, n_genes, cisrange_bp
cistrans = DataFrame(minpip = Float64[], class = String[], n_eqtl = Int[], n_genes = Int[], cisrange_bp = Int[])
for (label, minpip) in (("pip >= 0.8", 0.8), ("pip >= $(round(piplimit.marker, digits = 6))", piplimit.marker))
    mg = filter(r -> r.type == :marker && r.pip >= minpip, net)
    cls = eqtlclass.(mg.regulator, mg.target)
    println("  ", rpad(label * ":", 20),
            join([lpad(count(==(k), cls), 12) for k in EQTLCLASSES]), "   (",
            join([length(unique(mg.target[cls .== k])) for k in EQTLCLASSES], ", "), ")")
    for k in EQTLCLASSES
        push!(cistrans, (minpip, string(k), count(==(k), cls), length(unique(mg.target[cls .== k])), cisrange))
    end
end
CSV.write(joinpath(resultdir, "cis_trans_eqtl.tsv"), cistrans, delim = '\t')

# Chromosome sectors around the circle, arc length proportional to the bp span of
# the positions; `extra` adds sectors of a fixed fraction
function chromosome_sectors(chromosomes, bps; extra = Pair{String,Float64}[], gapfrac = 0.02)
    spans = combine(groupby(DataFrame(chromosome = chromosomes, bp = bps), :chromosome),
                    :bp => minimum => :minbp, :bp => maximum => :maxbp)
    sort!(spans, :chromosome)
    nsec = nrow(spans) + length(extra)
    avail = 1 - gapfrac * nsec - sum(last.(extra); init = 0.0)
    spans.lenfrac = avail .* (spans.maxbp .- spans.minbp .+ 1) ./ sum(spans.maxbp .- spans.minbp .+ 1)
    for (name, frac) in extra
        push!(spans, (chromosome = name, minbp = 0, maxbp = 1, lenfrac = frac))
    end
    spans.a0 = cumsum(spans.lenfrac) .- spans.lenfrac .+ gapfrac .* (0:nrow(spans)-1)
    return spans
end

# Angle of a position on a chromosome sector
function sectorangle(spans, ch, bp)
    row = spans[findfirst(==(ch), spans.chromosome), :]
    span = row.maxbp - row.minbp
    t = span == 0 ? 0.5 : (bp - row.minbp) / span
    return 2π * (row.a0 + row.lenfrac * clamp(t, 0, 1))
end

# White chromosome boxes with black edges and the chromosome name inside
function draw_sectors!(ax, spans; radius, width, fontsize)
    for row in eachrow(spans)
        pad = 0.004                                   # visible gap between boxes
        a0, a1 = 2π * row.a0 + pad, 2π * (row.a0 + row.lenfrac) - pad
        rout, rin = radius + width / 2, radius - width / 2
        outer = [Point2f(rout * cos(a), rout * sin(a)) for a in range(a0, a1; length = 100)]
        inner = [Point2f(rin * cos(a), rin * sin(a)) for a in range(a1, a0; length = 100)]
        poly!(ax, vcat(outer, inner); color = :white, strokecolor = INK2, strokewidth = 1)
        amid = 2π * (row.a0 + row.lenfrac / 2)
        t = text!(ax, radius .* Point2f(cos(amid), sin(amid)); text = string(row.chromosome),
                  fontsize = fontsize, font = :bold, color = INK, align = (:center, :center))
        translate!(t, 0, 0, 4)                        # labels above everything
    end
end

# Chromosome sectors (autosomes) and the angles of `plotgenes` on them, at their
# FlyBase position (`genepos`, the midpoint of the gene; plotgenes must be autosomal).
# The sectors span the markers, the FlyBase gene positions and `extrapos` (chromosomes, bps).
function gene_angles(plotgenes, markers; genepos = genepositions, extrapos = (String[], Int[]))
    gpvals = filter(p -> p[1] in AUTOSOMES, collect(values(genepos)))
    keepextra = in(AUTOSOMES).(extrapos[1])
    sectorchr = vcat(markerchromosome.(markers), first.(gpvals), extrapos[1][keepextra])
    sectorbp = vcat(markerbp.(markers), last.(gpvals), extrapos[2][keepextra])
    println("Genes plotted: $(length(plotgenes))")
    spans = chromosome_sectors(sectorchr, sectorbp)
    angle = Dict{String,Float64}(g => sectorangle(spans, genepos[g]...) for g in plotgenes)
    return angle, spans
end

# Square axis without decorations for a Circos plot
function circosaxis(pos; title = "")
    ax = Axis(pos; aspect = DataAspect(), title = title,
              limits = (-1.08, 1.08, -1.08, 1.08))
    hidedecorations!(ax); hidespines!(ax)
    return ax
end

# Points of a quadratic Bézier curve from p1 to p2, pulled towards the centre,
# followed by a NaN point, so that many curves can be drawn as one line
function bezierlink!(pts, p1, p2; n = 40, pull = 0.15f0)
    c = pull .* (p1 .+ p2)
    for s in range(0, 1; length = n)
        push!(pts, (1 - s)^2 .* p1 .+ 2 * (1 - s) * s .* c .+ s^2 .* p2)
    end
    push!(pts, Point2f(NaN, NaN))
    return pts
end

# Circos plot of the gene-gene effects with pip >= `minpip`, genes placed by
# gene_angles. Links are curves through the centre, coloured by pip (the most
# probable on top); gene dots are sized by the number of genes they regulate, and the
# `nlabel` genes regulating the most genes are named.
function circos_genes(net, markers; minpip, outfile, nlabel = 10)
    gg = net[(net.type .=== :gene) .& (net.pip .>= minpip) .& (net.regulator .!= net.target) .&
             autosomal.(net.regulator) .& autosomal.(net.target), :]
    sort!(gg, :pip)
    println("Gene-gene effects with pip >= $(round(minpip, digits = 6)): $(nrow(gg))")
    ggenes = unique(vcat(gg.regulator, gg.target))
    angle, spans = gene_angles(ggenes, markers)

    # Radii
    RG, RING, BANDWIDTH = 0.85, 0.97, 0.10
    pos(g, r = RG) = r .* Point2f(cos(angle[g]), sin(angle[g]))

    fig = Figure(; FIG(SIZE.circos)...)
    f = fs(SIZE.circos)
    ax = circosaxis(fig[1, 1]; title = "GRN.jl gene-gene effects ($(nrow(gg)))")

    # Links: quadratic Bézier curves pulled towards the centre, in one NaN-separated line
    if nrow(gg) > 0
        pts = Point2f[]
        cols = Float64[]
        for (r, t, p) in zip(gg.regulator, gg.target, gg.pip)
            n0 = length(pts)
            bezierlink!(pts, pos(r), pos(t))
            append!(cols, fill(p, length(pts) - n0))
        end
        lo = min(minpip, minimum(gg.pip))
        l = lines!(ax, pts; color = cols, colormap = PIPRAMP, colorrange = (lo, max(lo + eps(), 1.0)),
                   linewidth = 1, alpha = 0.6)
        Colorbar(fig[1, 2], l; label = "posterior inclusion probability", height = Relative(0.5), width = 0.8f)
    end

    # Chromosome boxes
    draw_sectors!(ax, spans; radius = RING, width = BANDWIDTH, fontsize = 0.7f)

    # Gene dots, sized by out-degree (none without gene-gene effects)
    outdeg = countmap(gg.regulator)
    if !isempty(ggenes)
        deg = Int[get(outdeg, g, 0) for g in ggenes]
        s = scatter!(ax, Point2f[pos(g) for g in ggenes]; color = ifelse.(deg .> 0, COL.gene, COL.other),
                     markersize = 4 .+ 3 .* sqrt.(deg), strokecolor = :white, strokewidth = 0.5)
        translate!(s, 0, 0, 2)
    end

    # Names of the main regulators, inside the circle
    for g in first(sort(collect(keys(outdeg)), by = g -> -outdeg[g]), nlabel)
        a = mod(angle[g], 2π)
        flip = π / 2 < a < 3π / 2
        t = text!(ax, pos(g, RG - 0.03); text = "$(g) ($(outdeg[g]))", fontsize = 0.7f, color = INK,
                  rotation = flip ? a + π : a, align = (flip ? :left : :right, :center))
        translate!(t, 0, 0, 3)
    end

    savefig(outfile, fig; exts = ("png", "pdf"))
    return fig
end

circos_genes(net, markers; minpip = piplimit.gene,
             outfile = "circos_genes")

# Circos plot of the GRN.jl network only: gene-gene effects (pip >= minpip.gene) and
# marker-gene effects (pip >= minpip.marker), with genes and markers on one ring just
# inside the chromosome boxes. Markers are at their own position, genes placed by
# gene_angles. Links are curves through the centre, coloured by the type of the
# regulator; marker links and marker dots are drawn after (on top of) the genes.
function circos_grn(net, markers; minpip, outfile,
                    genecolor = COL.gene, markercolor = COL.marker)
    gg = net[(net.type .=== :gene) .& (net.pip .>= minpip.gene) .& (net.regulator .!= net.target) .&
             autosomal.(net.regulator) .& autosomal.(net.target), :]
    mg = net[(net.type .=== :marker) .& (net.pip .>= minpip.marker) .& autosomal.(net.target), :]
    println("GRN.jl network: $(nrow(gg)) gene-gene and $(nrow(mg)) marker-gene effects")
    plotgenes = unique(vcat(gg.regulator, gg.target, mg.target))
    plotmarkers = unique(mg.regulator)
    angle, spans = gene_angles(plotgenes, markers)
    for m in plotmarkers
        angle[m] = sectorangle(spans, markerchromosome(m), markerbp(m))
    end

    # Radii
    R, RING, BANDWIDTH = 0.88, 0.97, 0.10
    pos(n) = R .* Point2f(cos(angle[n]), sin(angle[n]))

    fig = Figure(; FIG(SIZE.circos)...)
    f = fs(SIZE.circos)
    ax = circosaxis(fig[1, 1]; title = "")

    # Links: genes first, markers on top
    for (d, col, z) in ((gg, genecolor, 0.1), (mg, markercolor, 0.2))
        nrow(d) == 0 && continue
        pts = Point2f[]
        for (r, t) in zip(d.regulator, d.target)
            bezierlink!(pts, pos(r), pos(t))
        end
        l = lines!(ax, pts; color = (col, 0.5), linewidth = 1)
        translate!(l, 0, 0, z)
    end

    # Chromosome boxes
    draw_sectors!(ax, spans; radius = RING, width = BANDWIDTH, fontsize = 0.7f)

    # Dots: genes first, markers on top
    for (nodes, col, z) in ((plotgenes, genecolor, 1), (plotmarkers, markercolor, 2))
        isempty(nodes) && continue
        s = scatter!(ax, Point2f[pos(n) for n in nodes]; color = col, markersize = 6,
                     strokecolor = :white, strokewidth = 0.5)
        translate!(s, 0, 0, z)
    end

    #Legend(fig[1, 2],
    #       [LineElement(color = genecolor, linewidth = 0.25f), LineElement(color = markercolor, linewidth = 0.25f)],
    #       ["Gene-gene ($(nrow(gg)))", "Marker-gene ($(nrow(mg)))"], "Effect"; LEG(SIZE.circos)...)

    savefig(outfile, fig; exts = ("png", "pdf"))
    return fig
end

circos_grn(net, markers; minpip = piplimit,
           outfile = "circos_grn")

# ==================================================================
# 3. Overlap with previously estimated cis-eQTL (Pallares datasets only)
# ==================================================================
if haseqtl

# ------------------------------------------------------------------
# Keep only the most significant eQTL within a 100kb window (per gene and chromosome),
# unless present in our GRN
# ------------------------------------------------------------------
bprange = 100_000
netlist = (net.regulator .* net.target)[net.type .== :marker]
sort!(prevest, :p_wald)                      # most significant first
kept_bp = Dict{Tuple{String,String}, Vector{Int}}()   # (gene, chromosome) => positions of kept eQTLs
keep = zeros(Bool, nrow(prevest))

for (i, row) in enumerate(eachrow(prevest))
    bps = get!(kept_bp, (row.gene, markerchromosome(row.rs)), Int[])
    close = any(abs(row.ps - b) <= bprange for b in bps)
    keep[i] = !close | (row.rs * row.gene in netlist)
    close || push!(bps, row.ps)
end

prevest = prevest[keep, :]
println("Retained ", nrow(prevest), " eQTLs after 100kb deduplication (",
        count(==("cis"), prevest.type), " cis, ", count(==("trans"), prevest.type), " trans)")

# ------------------------------------------------------------------
# Build ONE graph over a single, shared node list.
# Genes/markers appearing in both networks are merged into one vertex.
# ------------------------------------------------------------------
nodes = unique(vcat(net.regulator, net.target, prevest.rs, prevest.gene))
id = Dict(name => i for (i, name) in enumerate(nodes))

gnet = SimpleGraph(length(nodes))
for (r, t, type, pip) in zip(net.regulator, net.target, net.type, net.pip)
    pip >= piplimit[type] && add_edge!(gnet, id[r], id[t])
end
for (r, t) in zip(prevest.rs, prevest.gene)
    add_edge!(gnet, id[r], id[t])
end

# ------------------------------------------------------------------
# Overlap in regions: distance from prior eQTLs to nearest retained marker
# ------------------------------------------------------------------
preregs = prevest[:, [:gene, :rs]]
curregs = DataFrame(gene = net.target[(net.type .== :marker) .& (net.pip .>= piplimit.marker)],
                    rs = net.regulator[(net.type .== :marker) .& (net.pip .>= piplimit.marker)])

for d in (preregs, curregs)
    d.chromosome = markerchromosome.(d.rs)
    d.bp = markerbp.(d.rs)
end

# Nearest value in a sorted vector (binary search)
function nearest_bp(sorted_v::Vector{Int}, x::Int)
    isempty(sorted_v) && return missing
    i = searchsortedfirst(sorted_v, x)
    i == 1 && return sorted_v[1]
    i > length(sorted_v) && return sorted_v[end]
    return abs(sorted_v[i] - x) < abs(sorted_v[i-1] - x) ? sorted_v[i] : sorted_v[i-1]
end

# For each (gene, chromosome, bp) in `to`: the nearest bp in `from` for the same gene on
# the same chromosome, and the distance
function add_nearest!(to::DataFrame, from::DataFrame)
    by_gene = Dict{Tuple{String,String}, Vector{Int}}()
    for (gene, ch, bp) in zip(from.gene, from.chromosome, from.bp)
        push!(get!(by_gene, (gene, ch), Int[]), bp)
    end
    sort!.(values(by_gene))
    to.closest_bp = [haskey(by_gene, (gene, ch)) ? nearest_bp(by_gene[(gene, ch)], bp) : missing
                     for (gene, ch, bp) in zip(to.gene, to.chromosome, to.bp)]
    to.closest_rs = [ismissing(bp) ? missing : chromosome * "_" * string(bp)
                     for (chromosome, bp) in zip(to.chromosome, to.closest_bp)]
    to.dist_bp = [ismissing(c) ? missing : abs(c - b) for (c, b) in zip(to.closest_bp, to.bp)]
    return to
end

# Histograms of the per-gene minimum distance: all, and those below `bplimit`
# (in kb, coloured by the method of the eQTL the distance is measured from)
function distance_histograms(d::DataFrame, what::String, suffix::String, col; bplimit = 100_000)
    regs = combine(groupby(d, :gene),
                   :dist_bp => (x -> any(!ismissing, x) ? minimum(skipmissing(x)) : missing) => :min_dist)
    println("Fraction of genes with no nearby $(what): ", sum(ismissing.(regs.min_dist)) / nrow(regs))
    subset!(regs, :min_dist => x -> .!ismissing.(x))
    regs.min_dist_kb = regs.min_dist ./ 1000
    xlabel = "distance to the nearest $(what) of the same gene (kb)"
    hist(d) = data(d) * mapping(:min_dist_kb => xlabel) * histogram(bins = 30) * visual(color = col)
    savefig("eqtl_distance_histogram_all$(suffix)",
            draw(hist(regs); axis = (ylabel = "genes",), figure = FIG(SIZE.single)))

    local_regs = subset(regs, :min_dist => x -> x .< bplimit)
    println("Fraction of local genes with nearest $(what) beyond $(bplimit) bp: ",
            1 - nrow(local_regs) / nrow(regs))
    savefig("eqtl_distance_histogram_local$(suffix)",
            draw(hist(local_regs); axis = (ylabel = "genes",), figure = FIG(SIZE.single)))
    return regs
end

# From the prior eQTL (aqua) to the nearest GRN.jl eQTL
add_nearest!(preregs, curregs)
regs = distance_histograms(preregs, "GRN.jl eQTL", "", COL.prior)

# Reverse direction: from the GRN.jl eQTL (orange) to the nearest prior eQTL
add_nearest!(curregs, preregs)
distance_histograms(curregs, "Pallares et al. eQTL", "_rev", COL.marker)

# ------------------------------------------------------------------
# Network plots around the genes with the closest prior-eQTL distances
# ------------------------------------------------------------------
# Marker colors: in both eQTL sets, prior only, est only, else
preveqtlset = Set(prevest.rs)
esteqtlset = Set(net.regulator[net.type .=== :marker])
COLOR_BOTH    = COL.shared
COLOR_PRIOR   = COL.prior
COLOR_EST     = COL.marker
COLOR_OTHER   = COL.other
geneset = Set(genes)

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
for i in 1:min(3, nrow(regs))
    node = regs.gene[i]
    println(node)
    v = id[node]
    sub, vmap = induced_subgraph(gnet, neighborhood(gnet, v, 4))
    sub_nodes = nodes[vmap]
    sub_colors = [n in geneset ? COL.gene : nodecolor(n; preveqtlset, esteqtlset) for n in sub_nodes]

    # layout: spring layouts look better than circular for irregular neighborhoods
    lay = Spring(; iterations = 1000000, C = 10.0)

    fig = Figure(; FIG(SIZE.network)...)
    f = fs(SIZE.network)
    ax = Axis(fig[1, 1]; title = "Network around $(node)",
              xautolimitmargin = (0.2, 0.2), yautolimitmargin = (0.2, 0.2))

    graphplot!(ax, sub;
        layout = lay,
        node_color = sub_colors,
        node_size = [n == node ? 30 : 18 for n in sub_nodes],   # highlight the focal gene
        node_strokecolor = INK, node_strokewidth = [n == node ? 2.5 : 0.5 for n in sub_nodes],
        edge_color = (INK2, 0.4),                               # translucent, thin edges
        edge_width = 1,
        nlabels = sub_nodes,
        nlabels_fontsize = 0.6f,
        nlabels_distance = 8,                                   # push labels outside nodes
        nlabels_color = INK,
    )
    Legend(fig[1, 2], [MarkerElement(color = c, marker = :circle, markersize = 0.8f) for c in
                       (COL.gene, COLOR_BOTH, COLOR_PRIOR, COLOR_EST, COLOR_OTHER)],
           ["Gene", "eQTL in both", "Pallares et al. eQTL", "GRN.jl eQTL", "Other marker"]; LEG(SIZE.network)...)

    hidedecorations!(ax); hidespines!(ax)
    savefig("network_$(i)_$(node)", fig; exts = ("pdf", "png", "eps"))
end

# ------------------------------------------------------------------
# Shared eQTLs: a (marker, gene) pair is shared when the other set has an eQTL
# for the same gene on the same chromosome within `bprange` bp (the rule of
# circos_double). Counted in both directions, and per gene.
# Written to results/{dataset}/shared_eqtl.tsv
# ------------------------------------------------------------------
bprange = 100_000
isshared(d) = coalesce.(d.dist_bp, typemax(Int)) .<= bprange
shared_cur, shared_pre = isshared(curregs), isshared(preregs)
identical = length(intersect(Set(zip(curregs.rs, curregs.gene)), Set(zip(preregs.rs, preregs.gene))))
genes_cur, genes_pre = Set(curregs.gene), Set(preregs.gene)
sharedsummary = DataFrame(
    measure = ["GRN.jl eQTL (marker-gene pairs)",
               "GRN.jl eQTL markers (distinct)",
               "GRN.jl eQTL shared with a prior eQTL",
               "Prior eQTL (marker-gene pairs)",
               "Prior eQTL markers (distinct)",
               "Prior eQTL shared with a GRN.jl eQTL",
               "Identical marker-gene pairs",
               "Genes with a GRN.jl eQTL",
               "Genes with a prior eQTL",
               "Genes with an eQTL in both",
               "Genes with a shared eQTL"],
    n = [nrow(curregs), length(unique(curregs.rs)), sum(shared_cur),
         nrow(preregs), length(unique(preregs.rs)), sum(shared_pre), identical,
         length(genes_cur), length(genes_pre), length(intersect(genes_cur, genes_pre)),
         length(unique(curregs.gene[shared_cur]))])
sharedsummary.window_bp .= bprange
println("Shared eQTL (same gene and chromosome, within $(bprange) bp):")
for row in eachrow(sharedsummary)
    println("  ", rpad(row.measure * ":", 40), row.n)
end
CSV.write(joinpath(resultdir, "shared_eqtl.tsv"), sharedsummary, delim = '\t')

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
    # autosomes only: genes and markers
    onautosome((r, g)) = autosomal(g) && markerchromosome(r) in AUTOSOMES
    filter!(onautosome, grn_links)
    filter!(onautosome, prior_links)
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

    # ---- chromosome sectors and gene positions (as in the other Circos plots) ----
    gene_angle, spans = gene_angles(unique(last.(link_pairs)), markers;
                                    extrapos = (mar_df.chromosome, mar_df.bp))
    bp2angle(ch, bp) = sectorangle(spans, ch, bp)

    # ---- radii (outside -> inside) ----------------------------------
    RG   = 0.33                # gene dots, innermost circle
    R1   = 0.90                # eQTL marker dots, middle layer
    RING = 0.97                # chromosome boxes, just outside the markers
    BANDWIDTH = 0.10           # radial thickness of the boxes

    # ---- marker positions at true genomic coordinates --------------
    mar_angle = Dict(rs => bp2angle(ch, bp)
                     for (rs, ch, bp) in zip(mar_df.rs, mar_df.chromosome, mar_df.bp))
    mar_pos = Point2f[R1 .* Point2f(cos(mar_angle[rs]), sin(mar_angle[rs])) for rs in mar_df.rs]

    gene_nodes = collect(keys(gene_angle))
    gene_pos = Point2f[RG .* Point2f(cos(gene_angle[g]), sin(gene_angle[g])) for g in gene_nodes]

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
    fig = Figure(; FIG(SIZE.double)...)
    f = fs(SIZE.double)
    axes = [circosaxis(fig[1, j]) for j in 1:2]

    # title, links, shared test (against the other panel), panel colour
    panels = [("Pallares et al. (2025)", prior_links, (r, g) -> near(grn_idx, r, g),   COLOR_PRIOR),
              ("GRN.jl",                 grn_links,   (r, g) -> near(prior_idx, r, g), COLOR_EST)]
    alpha_link, linklw = 0.5, 1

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
            a = l == 3 ? 0.9 : alpha_link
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

        # 2) chromosome boxes
        draw_sectors!(ax, spans; radius = RING, width = BANDWIDTH, fontsize = 0.7f)

        # 3) gene nodes (innermost) and markers (middle layer), no labels
        gp = scatter!(ax, gene_pos; color = COL.gene, markersize = 4, strokewidth = 0)
        translate!(gp, 0, 0, 1)
        mar_colors = [nodecolor(n) for n in mar_df.rs]
        layered_scatter!(ax, mar_pos, mar_colors; markersize = 4, strokewidth = 0)

        ax.title = title
    end

    #Legend(fig[2, 1:2], [[LineElement(color = c, linewidth = 0.25f)] for c in (COLOR_PRIOR, COLOR_EST, COLOR_BOTH)],
    #       ["Pallares et al. eQTL", "GRN.jl eQTL",
    #        "Shared (same gene and chromosome, ≤ $(bpwin ÷ 1000) kb)"];
    #       orientation = :horizontal, tellheight = true, LEG(SIZE.double)..., colgap = f)

    savefig(outfile, fig; exts = ("pdf", "png"))
    return fig
end

circos_double(curregs, preregs, net;
    piplimit = piplimit.marker,
    nodecolor = n -> nodecolor(n; preveqtlset = preveqtlset, esteqtlset = esteqtlset),
    bpwin = 100_000,
    outfile = "circos_double")

end # haseqtl
