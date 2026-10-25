#!/bin/bash

mkdir -p logs/snakemake
nohup pixi run snakemake --profile profiles/genomeDK  > logs/snakemake/$(date +%Y%m%d_%H%M%S).txt 2>&1 &

# srun --account=admixpop --nodelist=cn-1001 --pty bash
# cd /tmp/5913703/jl_I1Yx6Bax4B/results/grn

