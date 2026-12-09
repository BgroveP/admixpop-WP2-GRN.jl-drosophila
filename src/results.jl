# Convergence diagnostics of a GRN.jl run (based on preliminary_results.jl)
# Plots, for the residual variances (Rvar) and the inclusion probabilities of
# gene-gene (Gpi) and marker-gene (Qpi) effects, one value per gene:
#   ess_histograms.png              ESS per gene (vertical line: number of stored iterations)
#   ess_scatter.png                 ESS of Gpi and Qpi against the ESS of Rvar
#   pi_histograms.png               posterior mean of Gpi and Qpi per gene
#   {par}trace.png                  traces of all genes
#   {par}trace_worst.png            traces of the 10 genes with the lowest ESS
#   {par}trace_normalized.png       traces divided by the posterior mean
#   {par}trace_normalized_worst.png
# Usage: julia results.jl <grn output dir> <plot dir> <iterations: start:step:stop>
using AlgebraOfGraphics
using CairoMakie
using DataFrames
using GRN
using StatsBase

# Input
grndir, plotdir, iterationstring = ARGS
start, step, stop = parse.(Int, split(iterationstring, ":"))
iterations = start:step:stop   # the stored iterations of the chain
nworst = 10
mkpath(plotdir)

# Files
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
plt = data(esslong) * mapping(:ess, row = :parameter, color = :parameter) * histogram(bins = range(0, niter, length = 50), normalization = :pdf) +
      data(maxess) * mapping(:ess, row = :parameter) * visual(VLines)
save(joinpath(plotdir, "ess_histograms.png"), draw(plt))

# Densities of the posterior mean inclusion probabilities, in one panel
for (par, m) in pairs((Gpi = means.Gpi, Qpi = means.Qpi))
    println("$(par): min $(round(minimum(m), digits = 4)), median $(round(median(m), digits = 4)), max $(round(maximum(m), digits = 4))")
end
pidf = DataFrame("Gene-gene" => means.Gpi, "Marker-gene" => means.Qpi)
pilong = stack(pidf, ["Gene-gene", "Marker-gene"], variable_name = :effect, value_name = :pi)
plt = data(pilong) * mapping(:pi => "posterior mean of π", color = :effect => "") *
      AlgebraOfGraphics.density()
save(joinpath(plotdir, "pi_densities.png"), draw(plt; axis = (ylabel = "density",)))

# ESS of Gpi and Qpi against the ESS of Rvar, with the mean in bins of 10
esslong2 = stack(essdf, [:Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
esslong2.g = round.(esslong2.Rvar ./ 10) .* 10
esslong2sum = combine(groupby(esslong2, [:g, :parameter]), :ess => mean => :ess)
plt = data(esslong2) * mapping(:Rvar, :ess, col = :parameter, color = :parameter) * visual(Scatter) +
      data(esslong2sum) * mapping(:g, :ess, col = :parameter) * visual(Lines)
save(joinpath(plotdir, "ess_scatter.png"), draw(plt))

# Trace plots of a parameter: all genes and the genes with the lowest ESS
function traceplots(traces::Matrix{Float64}, e::Vector{Float64}, name::String)
    iters = collect(iterations[1:size(traces, 1)])
    df = DataFrame(traces, :auto)
    df.iteration = iters
    plt = data(stack(df, Not(:iteration))) * mapping(:iteration, :value, group = :variable) * visual(Lines)
    save(joinpath(plotdir, "$(name).png"), draw(plt))

    worst = sortperm(e)[1:min(nworst, length(e))]
    dfworst = DataFrame(traces[:, worst], "gene " .* string.(worst))
    dfworst.iteration = iters
    plt = data(stack(dfworst, Not(:iteration))) * mapping(:iteration, :value, color = :variable) * visual(Lines)
    save(joinpath(plotdir, "$(name)_worst.png"), draw(plt))
end

for par in (:Rvar, :Gpi, :Qpi)
    traces = read_output(paths[par])
    length(iterations) >= size(traces, 1) || error("$(paths[par]) has $(size(traces, 1)) iterations, but the chain $(iterationstring) stores $(length(iterations))")
    traceplots(traces, esss[par], "$(par)trace")
    traceplots(traces ./ permutedims(means[par]), esss[par], "$(par)trace_normalized")
end