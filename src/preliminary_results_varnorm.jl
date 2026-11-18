

# Packages
using GZip  
using GRN  
using DataFrames
using AlgebraOfGraphics
using CairoMakie

# Input
tmpdir = "/tmp/7225438/jl_fCHQLehsFo/results/grn/"
outdir = "results/grn_varnorm/"
pioutlimit = 0.95
gibssiterations = 300:10:3000

# Files
Rvarpath = "$(outdir)/base_residual_variance.bin.gz"
Feffpath = "$(outdir)/base_fixedeffects.bin.gz"
Gpipath = "$(outdir)/G_pi.bin.gz"
Qpipath = "$(outdir)/Q_pi.bin.gz"
Gpath = "$(outdir)/G_effects.bin.gz"
Qpath = "$(outdir)/Q_effects.bin.gz"


# Posterior means
Rvar = posterior_mean(Rvarpath)
Feff = posterior_mean(Feffpath)
Geff, Gpip, Giter = preliminary_posterior(Gpath)
Qeff, Qpip, Qiter = preliminary_posterior(Qpath)

# Get amounts from output
ngenes = length(Rvar)
nmarkers = Int(length(Qeff)/length(Rvar))

# Effective population sizes
Rvaress = ess(Rvarpath, 1:ngenes)

# Trace plots
## Rvar
Rvartraces = DataFrame(read_output(Rvarpath), :auto)
for i in axes(Rvartraces, 2); Rvartraces[:,i] ./= Rvar[i];end
Rvartraces.iteration .= gibssiterations
Rvartraceslong = stack(Rvartraces)
data(Rvartraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Rvartrace_varnorm.png", x)) 

## Example Rvars with small effective sample size
Rvaressdf = DataFrame(ess = Rvaress, par = 1:ngenes) |> sort
Rvartraceslong = stack(Rvartraces[:,Rvaressdf.par[1:10]], names(Rvartraces)[Rvaressdf.par[1:10]])
Rvartraceslong.iteration = repeat(collect(gibssiterations), outer = 10)
data(Rvartraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Rvartrace_example_varnorm.png", x)) 





#
Gpi = reshape(Gpi, ngenes, ngenes)
G = reshape(Geff, ngenes, ngenes) 
for i in 1:ngenes, j in 1:ngenes
    @views G[i,j] *= (Gpi[i,j] >= pioutlimit)
end

Gsparse = sparse(G)