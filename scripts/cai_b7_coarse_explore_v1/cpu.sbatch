#!/bin/bash
#SBATCH --job-name=cai-B7-coarse-explore-cpu
#SBATCH --partition=uri-cpu,cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:40:00
#SBATCH --output=/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b7-coarse-explore-cpu-%j.log
set -euo pipefail
source ./local.env
source scripts/cai_b7_coarse_explore_v1/environment.sh
python scripts/cai_b7_coarse_explore_v1/gate.py preflight "/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/b7-coarse-explore-v1/cpu-$SLURM_JOB_ID"
