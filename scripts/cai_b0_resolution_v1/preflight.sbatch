#!/bin/bash
#SBATCH --job-name=cai-B0-resolution-cpu
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=logs/cai-B0-resolution-cpu-%j.out
set -euo pipefail
source local.env
source scripts/cai_b0_resolution_v1/environment.sh
receipt="runs/cai-b0-resolution-v1/cpu-$SLURM_JOB_ID/LAUNCH_PASS.json"
python scripts/cai_b0_resolution_v1/gate.py preflight "runs/cai-b0-resolution-v1/cpu-$SLURM_JOB_ID"
python scripts/cai_b0_resolution_v1/launch.py "$receipt"
