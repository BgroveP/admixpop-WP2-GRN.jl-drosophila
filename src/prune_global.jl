
# Across-chromosome LD pruning (plink only prunes within chromosomes)
# The SNPs are visited in .bim order; a SNP is kept if its r2 with every SNP
# kept so far is below the threshold. Done in blocks of SNPs, so the full
# correlation matrix is never formed.
# Usage: julia prune_global.jl <genotypes.raw> <genotypes.bim> <r2> <output.prune.in>
#   genotypes.raw: plink2 --export A (columns after PHENOTYPE: one per SNP, in .bim order)
using CSV
using DataFrames
using LinearAlgebra
using Statistics

# Input
rawfile, bimfile, r2string, outfile = ARGS
r2 = parse(Float64, r2string)
blocksize = 1000
BLAS.set_num_threads(Threads.nthreads())   # the matrix products use the threads given with julia -t

# Genotypes (individuals x SNPs); the leading sample columns (FID may be absent) end with PHENOTYPE
header = split(readline(rawfile))
nsamplecols = findfirst(==("PHENOTYPE"), header)
Z = Matrix{Float64}(CSV.read(rawfile, DataFrame, drop = 1:nsamplecols, missingstring = "NA"))
snps = CSV.read(bimfile, DataFrame, header = false, delim = '\t', types = String)[:, 2]
size(Z, 2) == length(snps) || error("$(rawfile) has $(size(Z, 2)) SNPs, but $(bimfile) has $(length(snps))")
n, p = size(Z)

# Standardize, so that Z[:, i]' * Z[:, j] / (n - 1) is the correlation
mu = mean(Z, dims = 1)
sd = std(Z, dims = 1)
any(sd .== 0) && error("$(count(sd .== 0)) SNPs are monomorphic")
Z = (Z .- mu) ./ sd ./ sqrt(n - 1)

# Greedy pruning
kept = Int[]
for start in 1:blocksize:p
    block = start:min(start + blocksize - 1, p)
    Zb = Z[:, block]
    # Candidates in LD with a SNP kept in an earlier block
    removed = isempty(kept) ? falses(length(block)) :
              vec(any(abs2.(Z[:, kept]' * Zb) .>= r2, dims = 1))
    # Within the block, in order
    Rbb = abs2.(Zb' * Zb)
    keptblock = Int[]
    for i in eachindex(block)
        removed[i] && continue
        if all(Rbb[i, j] < r2 for j in keptblock)
            push!(keptblock, i)
        end
    end
    append!(kept, block[keptblock])
end
println("Keeping $(length(kept)) of $p SNPs (r2 < $r2 between all pairs)")

# Write
open(outfile, "w") do io
    foreach(s -> println(io, s), snps[kept])
end
