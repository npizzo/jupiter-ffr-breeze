#!/bin/bash
#SBATCH --job-name=cai-B0-resolution-analysis
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/cai-B0-resolution-analysis-%j.out
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tools/point4-analysis-env/bin/python scripts/cai_b0_resolution_v1/analyze.py "runs/cai-b0-resolution-v1/$1/parent"
