#!/usr/bin/env bash
# Run inside a GPU allocation. Parent directory must contain the validated t1000 F/G outputs.
set -euo pipefail
PARENT=${1:?Parent t1000 run directory required}
OUT=${2:?New output directory required}
ENVIRONMENT=${3:?Pinned Julia environment directory required}
JULIA_EXEC=${JULIA_EXEC:-julia}
SOURCE_DIR=$(cd -- "$(dirname -- "$0")" && pwd)
mkdir -p "$OUT"
"$JULIA_EXEC" -O0 --project="$ENVIRONMENT" "$SOURCE_DIR/continue.jl" cpu "$PARENT" "$OUT/cpu-reference"
mkdir "$OUT/gpu"
printf '%s\n' "$OUT/cpu-reference" > "$OUT/gpu/cpu-check-location.txt"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > "$OUT/gpu/hardware.csv"
"$JULIA_EXEC" -O0 --project="$ENVIRONMENT" "$SOURCE_DIR/continue.jl" gpu "$PARENT" "$OUT/gpu" "$OUT/cpu-reference"
# Analyze on the compute system: python analyze.py INITIAL_BASE PILOT_T100 PARENT_T1000 OUT/gpu OUT/gpu PUBLICATION_DIR
