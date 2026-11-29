#!/bin/bash
#SBATCH --job-name=cai-B0-recovery-analysis
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b0-recovery-analysis-%j.log
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(tools/point4-analysis-env/bin/python scripts/cai_b0_resolution_recovery_v1/merge.py "$1")
tools/point4-analysis-env/bin/python scripts/cai_b0_resolution_recovery_v1/analyze.py "$out"
