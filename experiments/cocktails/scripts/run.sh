#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
export CLOCK_MODEL_WORK="${CLOCK_MODEL_WORK:-$root/../../clock-reproduction/frozen-model}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" JAVA_TOOL_OPTIONS="${JAVA_TOOL_OPTIONS:--XX:ActiveProcessorCount=8}"
mkdir -p "$root/results"
(cd "$CLOCK_MODEL_WORK" && sha256sum --check model-sha256.txt)
"${RSCRIPT:-Rscript}" --vanilla "$root/scripts/score.R" "$root" "$CLOCK_MODEL_WORK"
"${PYTHON:-python3}" "$root/scripts/compare.py"
