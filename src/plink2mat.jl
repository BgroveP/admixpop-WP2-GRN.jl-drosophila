
# Load packages
using SnpArrays

# Read plink files
plinkgeno = SnpArray(SnpArrays.datadir("mouse.bed"))
plinkgeno = SnpArray("data/")
geno = convert(Matrix{Float64}, plinkgeno)

# Write
