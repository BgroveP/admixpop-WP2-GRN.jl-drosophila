
# Load packages
using CSV
using DataFrames
using DelimitedFiles
using Statistics

# Input
genofile = "data/filtered/genotypes.raw"
exprfile = "data/initial/gene_expression_log2.txt"

# Read the genotypes and samples
genotypes = CSV.read(genofile, DataFrame; 
        missingstring = "NA", 
        types = Int, 
        drop = 1:6)

genosamples = CSV.read(genofile, DataFrame; 
        missingstring = "NA", 
        select = 1:2)

geneexpr = CSV.read(exprfile, DataFrame)

# Get loci with no missing genotypes
keeploci = .~any.(eachcol(ismissing.(genotypes)))
println("Number of loci with no missing genotypes $(sum(keeploci))")

# Check minor allele frequencies
afs = mean.(eachcol(genotypes[:,keeploci])) ./2
mafs = min.(afs, 1 .- afs)

# Subset loci using LD pruning
cors = abs.(cor(Matrix(genotypes[:,keeploci])))
sum(cors .>= 0.8)

# summaries
function summarizeloci(i)
        loci = DataFrame(locus = names(i))
        nameparts = split.(loci.locus, "_")
        loci.chromosome = getindex.(nameparts, 1)
        loci.basepair = parse.(Int, getindex.(nameparts, 2))
        loci.inx = axes(loci, 1)
        sort!(loci, [:chromosome, :basepair])
        loci.outx = axes(loci, 1)
        loci.anymissing .= false
        for l in axes(loci, 1)
                loci.anymissing[l] = any(ismissing.(i[:, loci.locus[l]]))
        end
        return loci
end

prefilter = summarizeloci(genotypes)
postfilter = summarizeloci(genotypes[:,keeploci])

CSV.write("data/final/loci_prefilter", prefilter)
CSV.write("data/final/loci_postfilter", postfilter)

# Expression data
# Remove gene expression on the X chromosome
deleteat!(geneexpr, contains.(geneexpr[:,1], "XLOC_"))

# Subset such that only expressions are kept in a matrix (transposed for GRN)
geneexprmat = Matrix(geneexpr[:,2:end])'
genes = geneexpr[:,1]
exprsamples = "line_" .* getindex.(split.(names(geneexpr)[2:end], "_"), 1)

# Make sure that all lines with expressions have genotypes
all(in.(exprsamples, [genosamples.IID])) || error("Not all lines with gene expression has genotype")

# Create genotyperow vector
genoroworder = zeros(Int, size(exprsamples))
for i in axes(exprsamples, 1)
        genoroworder[i] = findfirst(genosamples.IID .== exprsamples[i])
end

# Write files
writedlm("data/final/geneexpressions.csv", geneexprmat, ',')
CSV.write("data/final/genes.csv", DataFrame(gene = genes), header = false)
CSV.write("data/final/loci.csv", postfilter[:,["locus"]], header = false)
CSV.write("data/final/samples.csv", DataFrame(sample = exprsamples), header = false)
CSV.write("data/final/genotypes.csv", genotypes[genoroworder,keeploci][:, sort(postfilter, :inx).outx], header = false)
