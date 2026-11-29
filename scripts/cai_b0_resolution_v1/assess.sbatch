#!/bin/bash
#SBATCH --job-name=cai-B0-resolution-verdict
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/cai-B0-resolution-verdict-%j.out
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
tools/point4-analysis-env/bin/python scripts/cai_b0_resolution_v1/assess.py runs/cai-b0-resolution-v1
