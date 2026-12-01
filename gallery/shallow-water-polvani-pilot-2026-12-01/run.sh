#!/usr/bin/env bash
# Run within an allocated GPU job; keep outputs on the compute system.
set -euo pipefail
OUTPUT_BASE=${1:?output directory required}
JULIA_PROJECT=${2:?pinned Julia environment directory required}
JULIA_EXEC=${JULIA_EXEC:-julia}
PYTHON_EXEC=${PYTHON_EXEC:-python3}
SOURCE_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$OUTPUT_BASE"
OUTPUT_BASE=$(cd -- "$OUTPUT_BASE" && pwd)
"$PYTHON_EXEC" "$SOURCE_DIR/initialize.py" "$OUTPUT_BASE/initial"
"$JULIA_EXEC" -O0 --project="$JULIA_PROJECT" "$SOURCE_DIR/driver.jl" cpu "$OUTPUT_BASE/initial" "$OUTPUT_BASE/cpu-checks"
mkdir -p "$OUTPUT_BASE/run"
printf '%s\n' "$OUTPUT_BASE/cpu-checks" > "$OUTPUT_BASE/run/cpu-check-location.txt"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > "$OUTPUT_BASE/run/hardware.csv"
"$JULIA_EXEC" -O0 --project="$JULIA_PROJECT" "$SOURCE_DIR/driver.jl" gpu "$OUTPUT_BASE/initial" "$OUTPUT_BASE/run" "$OUTPUT_BASE/cpu-checks"
"$PYTHON_EXEC" "$SOURCE_DIR/analyze.py" "$OUTPUT_BASE" "$OUTPUT_BASE/run" "$OUTPUT_BASE/publication"
