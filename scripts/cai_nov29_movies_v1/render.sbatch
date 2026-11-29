#!/bin/bash
#SBATCH --job-name=cai-nov29-movie
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=logs/cai-nov29-movie-%j.out
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$PWD/work/mpl-cai-nov29-$1"
tools/point4-analysis-env/bin/python scripts/cai_nov29_movies_v1/render.py "$1"
