#!/bin/bash
#SBATCH --job-name=cai-B0-recovery
#SBATCH --partition=uri-gpu,gpu-highvram
#SBATCH --constraint=(a100|h100)&vram80
#SBATCH --exclude=uri-gpu006
#SBATCH --gpus=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b0-recovery-%j.log
set -euo pipefail
source local.env
source scripts/cai_b0_resolution_recovery_v1/environment.sh
python scripts/cai_b0_resolution_recovery_v1/gate.py verify "$1"
"$JULIA_BIN" --pkgimages=no --project="$TE_PROJECT" scripts/cai_b0_resolution_recovery_v1/driver.jl production "/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b0-resolution-recovery-v1/$2" "$2"
