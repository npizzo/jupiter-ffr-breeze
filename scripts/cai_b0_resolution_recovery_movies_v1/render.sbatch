#!/bin/bash
#SBATCH --job-name=cai-B0-resolution-movie
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b0-recovery-movie-%j.log
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/work/mpl-resolution-$1"
tools/point4-analysis-env/bin/python scripts/cai_b0_resolution_recovery_movies_v1/render.py "$1"
