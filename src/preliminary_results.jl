
# Packages
using AlgebraOfGraphics
using CairoMakie
using DataFrames
using GRN  
using GZip  
using StatsBase

# Input
tmpdir = "/tmp/7640743/jl_UHo7yluP8V/results/grn"
suffix = "dgrp"   # dataset
outdir = "results/$(suffix)/grn/"
pioutlimit = 0.95
gibssiterations = 40000:10:70000

# Files
#outdir = tmpdir
Rvarpath = "$(outdir)/base_residual_variance.bin.gz"
Feffpath = "$(outdir)/base_fixedeffects.bin.gz"
Gpipath = "$(outdir)/G_pi.bin.gz"
Qpipath = "$(outdir)/Q_pi.bin.gz"
Gpath = "$(outdir)/G_effects.bin.gz"
Qpath = "$(outdir)/Q_effects.bin.gz"

# Posterior means
niter = preliminary_posterior(Rvarpath).iterations
Rvar = preliminary_posterior(Rvarpath).mean
Gpi = preliminary_posterior(Gpipath).mean
Qpi = preliminary_posterior(Qpipath).mean
#Feff = preliminary_posterior(Feffpath).mean
#Geff, Gpip, Giter = preliminary_posterior(Gpath)
#Qeff, Qpip, Qiter = preliminary_posterior(Qpath)

# Get amounts from output
ngenes = length(Rvar)
#nmarkers = Int(length(Qeff)/length(Rvar))

# Effective population sizes
Rvaress = ess(Rvarpath, 1:ngenes)
Gpiess = ess(Gpipath, 1:ngenes)
Qpiess = ess(Qpipath, 1:ngenes)

## Histograms
esss = DataFrame(gene = 1:ngenes, Rvar = Rvaress, Gpi = Gpiess, Qpi = Qpiess)
essslong = stack(esss, [:Rvar, :Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
maxesss = stack(DataFrame(Rvar = niter, Gpi = niter, Qpi = niter), [:Rvar, :Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
(data(essslong) * mapping(:ess, row = :parameter, color = :parameter) * histogram(bins=range(0, niter, length=50), normalization=:pdf) + data(maxesss) * mapping(:ess, row = :parameter) * visual(VLines)) |> draw |> (x -> save("plots/ess_histograms_$(suffix).png", x)) 

## Scatter plots
essslong2 = stack(esss, [:Gpi, :Qpi], variable_name = :parameter, value_name = :ess)
essslong2.g = round.(essslong2.Rvar ./ 10) * 10
essslong2_sum = combine(groupby(essslong2, [:g, :parameter]), :ess => mean => :ess)
(data(essslong2) * mapping(:Rvar, :ess, col = :parameter, color = :parameter) * visual(Scatter) + data(essslong2_sum) * mapping(:g, :ess, col = :parameter) * visual(Lines) ) |> draw |> (x -> save("plots/ess_scatter_$(suffix).png", x)) 

# Trace plots
## Rvar
### As-is
Rvartraces = DataFrame(read_output(Rvarpath), :auto)
Rvartraces.iteration .= gibssiterations[1:nrow(Rvartraces)]
Rvartraceslong = stack(Rvartraces)
data(Rvartraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Rvartrace_$(suffix).png", x)) 

Rvaressdf = DataFrame(ess = Rvaress, par = 1:ngenes) |> sort
Rvartraceslong = stack(Rvartraces[:,Rvaressdf.par[1:10]], names(Rvartraces)[Rvaressdf.par[1:10]])
Rvartraceslong.iteration = repeat(collect(gibssiterations[1:nrow(Rvartraces)]), outer = 10)
data(Rvartraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Rvartrace_worst_$(suffix).png", x)) 

### Normalized
Rvartraces = DataFrame(read_output(Rvarpath), :auto)
for i in axes(Rvartraces, 2); Rvartraces[:,i] ./= Rvar[i];end
Rvartraces.iteration .= gibssiterations[1:nrow(Rvartraces)]
Rvartraceslong = stack(Rvartraces)
data(Rvartraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Rvartrace_normalized_$(suffix).png", x)) 

Rvaressdf = DataFrame(ess = Rvaress, par = 1:ngenes) |> sort
Rvartraceslong = stack(Rvartraces[:,Rvaressdf.par[1:10]], names(Rvartraces)[Rvaressdf.par[1:10]])
Rvartraceslong.iteration = repeat(collect(gibssiterations[1:nrow(Rvartraces)]), outer = 10)
data(Rvartraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Rvartrace_normalized_worst_$(suffix).png", x)) 

## Gene-gene pi
### As-is
Gpitraces = DataFrame(read_output(Gpipath), :auto)
Gpitraces.iteration .= gibssiterations[1:nrow(Gpitraces)]
Gpitraceslong = stack(Gpitraces)
data(Gpitraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Gpitrace_$(suffix).png", x)) 

Gpiessdf = DataFrame(ess = Gpiess, par = 1:ngenes) |> sort
Gpitraceslong = stack(Gpitraces[:,Gpiessdf.par[1:10]], names(Gpitraces)[Gpiessdf.par[1:10]])
Gpitraceslong.iteration = repeat(collect(gibssiterations[1:nrow(Gpitraces)]), outer = 10)
data(Gpitraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Gpitrace_worst_$(suffix).png", x)) 

### Normalized
Gpitraces = DataFrame(read_output(Gpipath), :auto)
for i in axes(Gpitraces, 2); Gpitraces[:,i] ./= Gpi[i];end
Gpitraces.iteration .= gibssiterations[1:nrow(Gpitraces)]
Gpitraceslong = stack(Gpitraces)
data(Gpitraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Gpitrace_normalized_$(suffix).png", x)) 

Gpiessdf = DataFrame(ess = Gpiess, par = 1:ngenes) |> sort
Gpitraceslong = stack(Gpitraces[:,Gpiessdf.par[1:10]], names(Gpitraces)[Gpiessdf.par[1:10]])
Gpitraceslong.iteration = repeat(collect(gibssiterations[1:nrow(Gpitraces)]), outer = 10)
data(Gpitraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Gpitrace_normalized_worst_$(suffix).png", x)) 

## Gene-marker pi
### As-is
Qpitraces = DataFrame(read_output(Qpipath), :auto)
Qpitraces.iteration .= gibssiterations[1:nrow(Qpitraces)]
Qpitraceslong = stack(Qpitraces)
data(Qpitraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Qpitrace_$(suffix).png", x)) 

Qpiessdf = DataFrame(ess = Qpiess, par = 1:ngenes) |> sort
Qpitraceslong = stack(Qpitraces[:,Qpiessdf.par[1:10]], names(Qpitraces)[Qpiessdf.par[1:10]])
Qpitraceslong.iteration = repeat(collect(gibssiterations[1:nrow(Qpitraces)]), outer = 10)
data(Qpitraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Qpitrace_worst_$(suffix).png", x)) 

### Normalized
Qpitraces = DataFrame(read_output(Qpipath), :auto)
for i in axes(Qpitraces, 2); Qpitraces[:,i] ./= Qpi[i];end
Qpitraces.iteration .= gibssiterations[1:nrow(Qpitraces)]
Qpitraceslong = stack(Qpitraces)
data(Qpitraceslong) * mapping(:iteration, :value, group = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Qpitrace_normalized_$(suffix).png", x)) 

Qpiessdf = DataFrame(ess = Qpiess, par = 1:ngenes) |> sort
Qpitraceslong = stack(Qpitraces[:,Qpiessdf.par[1:10]], names(Qpitraces)[Qpiessdf.par[1:10]])
Qpitraceslong.iteration = repeat(collect(gibssiterations[1:nrow(Qpitraces)]), outer = 10)
data(Qpitraceslong) * mapping(:iteration, :value, color = :variable) * visual(Lines) |> 
        draw |> 
        (x -> save("plots/Qpitrace_normalized_worst_$(suffix).png", x)) 
