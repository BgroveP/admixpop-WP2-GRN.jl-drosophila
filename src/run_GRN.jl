# Run GRN for one dataset
# Usage: julia run_GRN.jl <datadir> <outdir> <iterations: start:step:stop> [--no-gene-gene]
# With --no-gene-gene, only marker-gene effects are estimated: every gene gets an empty
# list of candidate regulator genes (Gcandidates), so the gene-gene effects stay zero.
using DelimitedFiles
using GRN

# Input
length(ARGS) in (3, 4) && (length(ARGS) == 3 || ARGS[4] == "--no-gene-gene") ||
    error("Usage: julia run_GRN.jl <datadir> <outdir> <iterations: start:step:stop> [--no-gene-gene] (got: $(join(ARGS, ' ')))")
datadir, outdir, iterationstring = ARGS[1:3]
genegene = length(ARGS) == 3
start, step, stop = parse.(Int, split(iterationstring, ":"))
iterations = start:step:stop   # not range(start, step, stop): that is range(start, stop, length)
tmpdir = joinpath(tempname(), outdir)

# Load the input
Y = readdlm(joinpath(datadir, "geneexpressions.csv"), ',')
M = readdlm(joinpath(datadir, "genotypes.csv"), ',')
X = readdlm(joinpath(datadir, "fixeddesignmatrix.csv"), ',')

# Priors: no candidate regulator genes without gene-gene effects
priors = genegene ? (;) : (Gcandidates = [Int[] for _ in 1:size(Y, 2)],)
println(genegene ? "Gene-gene and marker-gene effects" : "Marker-gene effects only (no gene-gene effects)")

@time grn(Y, M, iterations, X = X, priors = priors, outpath = tmpdir, overwrite = true, format=:bin)
isdir(outdir) && rm(outdir, recursive = true, force = true)
mv(tmpdir, outdir, force = true)
