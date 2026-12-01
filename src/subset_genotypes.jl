
# Genotypes in GRN.jl format: one row per sample (rows as in samples.tsv), one
# column per SNP (allele counts 0/1/2). A genotype shared by several samples
# (DGRP: one line, several samples) is repeated.
# Usage: julia subset_genotypes.jl <genotypes.raw> <genotypes.bim> <samples.tsv> <outdir>
#   genotypes.raw: plink2 --export A (columns after PHENOTYPE: one per SNP, in .bim order)
#   samples.tsv:   header: sample, genotype (genotype = IID in the genotype data)
# Output (in <outdir>): genotypes.csv (no header), loci.csv (SNP id of each column)
using CSV
using DataFrames
using DelimitedFiles

# Input
rawfile, bimfile, samplefile, outdir = ARGS

# Genotypes; the leading sample columns (FID may be absent) end with PHENOTYPE
header = split(readline(rawfile))
nsamplecols = findfirst(==("PHENOTYPE"), header)
genotypes = Matrix{Int}(CSV.read(rawfile, DataFrame, drop = 1:nsamplecols, missingstring = "NA"))
genosamples = CSV.read(rawfile, DataFrame, select = ["IID"], types = String).IID
loci = CSV.read(bimfile, DataFrame, header = false, delim = '\t', types = String)[:, 2]
size(genotypes, 2) == length(loci) || error("$(rawfile) has $(size(genotypes, 2)) SNPs, but $(bimfile) has $(length(loci))")

# Samples with gene expressions; all must have genotypes
samples = CSV.read(samplefile, DataFrame, types = String)
missingids = setdiff(samples.genotype, genosamples)
isempty(missingids) || error("$(length(missingids)) samples with gene expression have no genotype, e.g. $(first(missingids))")

# One genotype row per sample
genorow = Dict(id => i for (i, id) in enumerate(genosamples))
M = genotypes[[genorow[id] for id in samples.genotype], :]

# Write
writedlm(joinpath(outdir, "genotypes.csv"), M, ',')
writedlm(joinpath(outdir, "loci.csv"), loci)
println("Wrote genotypes of $(size(M, 1)) samples ($(length(unique(samples.genotype))) genotypes) and $(size(M, 2)) SNPs")
