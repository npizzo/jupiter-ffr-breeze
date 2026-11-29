#!/bin/bash
#SBATCH --job-name=cai-B0-recovery-cpu
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b0-recovery-cpu-%j.log
set -euo pipefail
source local.env
source scripts/cai_b0_resolution_recovery_v1/environment.sh
out="/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b0-resolution-recovery-v1/cpu-$SLURM_JOB_ID"
python scripts/cai_b0_resolution_recovery_v1/gate.py preflight "$out"
python scripts/cai_b0_resolution_recovery_v1/launch.py "$out/LAUNCH_PASS.json"
