# admixpop-WP2-GRN.jl-drosophila

Pipeline for estimating **gene regulatory networks (GRNs)** in *Drosophila* using genotype and gene expression data, jointly modelled with [GRN.jl](https://github.com/BgroveP/GRN).

## Datasets

Three datasets go through the same rules, selected with the `{dataset}` wildcard (see `datasets:` in `config.yaml`):

| dataset        | source | genotypes | expression |
|----------------|--------|-----------|------------|
| `dgrp`         | DGRP release 2 (purebred lines) | DGRP2 bed/bim/fam | GSE117850, log2 FPKM, genes in the networks of the paper |
| `outbred_body` | Outbred population, [Edmond doi:10.17617/3.8JLETW](https://doi.org/10.17617/3.8JLETW) | VCF imputed with Beagle | VOOM-normalized body expression (GEMMA fam file) |
| `outbred_head` | as above | as above | VOOM-normalized head expression |

## Overview

The pipeline is built with [Snakemake](https://snakemake.readthedocs.io/) and managed with [pixi](https://pixi.sh). It:

1. Downloads the data to `data/initial/dgrp/` and `data/initial/outbred/`
   (one job per file). The outbred VCF is imputed with Beagle once
   (`data/phased/outbred/`) and shared by the head and body datasets.
2. Filters genotypes per dataset with `plink2` (autosomes 2L/2R/3L/3R/4, and X for
   datasets with only females (`female_only` in `config.yaml`: the Pallares datasets),
   biallelic SNPs, no missing genotypes, dataset-specific MAF; for outbred
   data only individuals with expression in that tissue) → `data/filtered/{dataset}/`.
3. LD-prunes them with dataset-specific window/step/r² → `data/pruned/{dataset}/`.
4. Subsets expressions, genotypes and builds the fixed-effect design matrix
   → `data/final/{dataset}/` (`geneexpressions.csv`, `genes.csv`, `samples.csv`,
   `genotypes.csv`, `fixeddesignmatrix.tsv`). DGRP: sex + line + sex×line;
   outbred: intercept + batch (factor) + GEMMA covariates. Genes are kept only
   if they have a FlyBase position on an autosome or a sex chromosome (`data/annotation/{dataset}/gene_positions.tsv`,
   FlyBase release per dataset in `config.yaml` to match the genome build).
5. Runs GRN (`src/run_GRN.jl`) for the datasets listed under
   `grn:` in `config.yaml` → `results/{dataset}/grn/`.

A single dataset can be built with e.g. `pixi run snakemake --cores 10 data/final/outbred_head/genotypes.csv`.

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