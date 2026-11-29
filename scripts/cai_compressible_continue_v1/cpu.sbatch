#!/bin/bash
#SBATCH --job-name=cai-compressible-continue-cpu
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:40:00
#SBATCH --output=logs/cai-compressible-continue-cpu-%j.out
set -euo pipefail
source ./local.env
source scripts/cai_compressible_continue_v1/environment.sh
python scripts/cai_compressible_continue_v1/gate.py preflight "runs/cai-compressible-continue-v1/cpu-$SLURM_JOB_ID"
