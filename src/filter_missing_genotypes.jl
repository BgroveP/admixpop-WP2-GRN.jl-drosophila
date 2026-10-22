

using CSV
using DataFrames

genotypes = CSV.read("data/genotypes.raw", DataFrame; 
        missingstring = "NA", 
        types = Int, 
        drop = 1:6)

samples = CSV.read("data/genotypes.raw", DataFrame; 
        missingstring = "NA", 
        select = 1:2)

