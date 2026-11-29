#!/bin/bash
#SBATCH --job-name=cai-B0-resolution-movie
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=logs/cai-B0-resolution-movie-%j.out
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/work/mpl-resolution-$1"
tools/point4-analysis-env/bin/python scripts/cai_b0_resolution_movies_v1/render.py "$1"
