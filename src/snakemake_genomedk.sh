#!/bin/bash

mkdir -p logs/snakemake
nohup pixi run snakemake --profile profiles/genomeDK  > logs/snakemake/$(date +%Y%m%d_%H%M%S).txt 2>&1 &

# sbatch --account=admixpop --nodelist=cn-1001 --wrap="ll -ht /tmp/5913703/jl_I1Yx6Bax4B/results/grn"

