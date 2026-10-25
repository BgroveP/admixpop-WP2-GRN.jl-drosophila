# admixpop-WP2-GRN.jl-drosophila

Pipeline for estimating **gene regulatory networks (GRNs)** in *Drosophila* using genotype data from the Drosophila Genetic Reference Panel (DGRP release 2) and gene expression data, jointly modelled with [GRN.jl](https://github.com/BgroveP/GRN).

## Overview

The pipeline is built with [Snakemake](https://snakemake.readthedocs.io/) and managed with [pixi](https://pixi.sh). It:

1. Downloads DGRP2 genotypes (bed/bim/fam) and DGRP RNA-seq gene expression
   data (GSE117850, log2 FPKM) — URLs are set in `config.yaml`.
2. Filters genotypes with `plink2` (autosomal chromosomes 2L/2R/3L/3R/4,
   MAF ≥ 0.01, SNPs only, no missing genotypes) and LD-prunes them
   (50 SNPs window, 5 SNP step, r² < 0.2).
3. Converts genotypes to a plain matrix and matches samples to the
   expression data (`src/combine_and_filter.jl`), writing
   `data/final/geneexpressions.csv` and `data/final/genotypes.csv`.
4. Runs the GRN analysis (`src/run_GRN.jl`) with `grn(Y, M, 1500:50:2500, ...)`,
   producing marker–gene effect estimates in `results/grn/Q_effects.tsv.gz`.

## Requirements

- Linux (x86-64)
- [pixi](https://pixi.sh) (installs Snakemake, Julia, plink2, and the
  Snakemake SLURM executor plugin automatically)
- A SLURM cluster if using the provided `profiles/genomeDK` profile

## Usage

```bash
git clone https://github.com/BgroveP/admixpop-WP2-GRN.jl-drosophila.git
cd admixpop-WP2-GRN.jl-drosophila

# Install the environment (snakemake, julia, plink2)
pixi install

# Set up the Julia project (installs CSV, DataFrames, DelimitedFiles, GRN.jl)
pixi run julia --project=. src/setup.jl

# Dry run to check the workflow
pixi run snakemake -n

# Run locally
pixi run snakemake --cores 10

# Or on a SLURM cluster (GenomeDK profile: admixpop account)
pixi run snakemake --profile profiles/genomeDK

# Or launch it in the background (GenomeDK)
bash src/snakemake_genomedk.sh