
# Load packages
using CSV
using DataFrames
using DelimitedFiles
using Statistics
using XLSX

# Input
genofile = "data/pruned/genotypes.raw"
exprfile = "data/initial/gene_expression_log2.txt"
genelistfile = "data/initial/genelist.xlsx"

# Read the genotypes and samples
## Genotypes
genotypes = CSV.read(genofile, DataFrame; 
        missingstring = "NA", 
        types = Int, 
        drop = 1:6)

genosamples = CSV.read(genofile, DataFrame; 
        missingstring = "NA", 
        select = 1:2)

## Expressions
geneexpr = CSV.read(exprfile, DataFrame)
genelistwkbook = readxlsx(genelistfile)["Table S2A"]["A3:I17099"]

## Gene list
genelist = DataFrame(gene = genelistwkbook[:,1], location = genelistwkbook[:,5], inDGRP = genelistwkbook[:,7] .== "Yes")
tmpparts = split.(genelist.location, ":")
genelist.chromosome = getindex.(tmpparts, 1)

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
# Remove sex-chromosomes and genes not expressed in DGRP
deleteat!(genelist, (genelist.chromosome .== "X") .| (genelist.chromosome .== "Y"))
deleteat!(genelist, .~genelist.inDGRP)

# Remove genes that are mostly determined by sex
ogenesexdif = DataFrame(gene = geneexpr[:,1], F= 0.0)
tmp = Matrix(geneexpr[:,2:end])
for r in axes(geneexpr, 1)
        oavg = mean(tmp[r,:])
        favg = mean(tmp[r,[1:4:end 2:4:end]])
        mavg = mean(tmp[r,[3:4:end 4:4:end]])

        ovar = var(tmp[r,:]) 
        svar = 1/2 .* (var(tmp[r,[1:4:end 2:4:end]] .- favg) + var(tmp[r,[3:4:end 4:4:end]] .- mavg))
        ogenesexdif.F[r] = svar/ovar
end
leftjoin!(genelist, ogenesexdif, on = :gene)


# Subset such that only expressions are kept in a matrix (transposed for GRN)
geneexpr2 = leftjoin(genelist, geneexpr, on = "gene" => "GENE ID")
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
