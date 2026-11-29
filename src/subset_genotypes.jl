# Order genotypes (plink .raw) as the expression samples
# Usage: julia subset_genotypes.jl <genotypes.raw> <samples.csv> <output.csv>
#   samples.csv: no header, columns: expression sample id, genotype id (IID)
using CSV
using DataFrames

# Input
genofile, samplefile, outfile = ARGS

# Read the genotypes
## Leading sample columns (FID may be absent) end with PHENOTYPE
header = split(readline(genofile))
nsamplecols = findfirst(==("PHENOTYPE"), header)
genotypes = CSV.read(genofile, DataFrame, types = Int, drop = 1:nsamplecols)
genosamples = CSV.read(genofile, DataFrame, select = ["IID"], types = String)

# Read the gene expression samples
samples = CSV.read(samplefile, DataFrame, header = ["sample", "genotype"], types = String)

# Make sure that all samples with expressions have genotypes
missingids = setdiff(samples.genotype, genosamples.IID)
isempty(missingids) || error("$(length(missingids)) samples with gene expression have no genotype, e.g. $(first(missingids))")

# Create genotype row vector
genorow = Dict(id => i for (i, id) in enumerate(genosamples.IID))
genoroworder = [genorow[id] for id in samples.genotype]

# Write files
CSV.write(outfile, genotypes[genoroworder,:], header = false)
