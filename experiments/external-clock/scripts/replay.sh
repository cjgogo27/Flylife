#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
export CLOCK_MODEL_WORK="${CLOCK_MODEL_WORK:-$root/../../clock-reproduction/frozen-model}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
rscript="${RSCRIPT:-Rscript}"
python="${PYTHON:-python3}"
mkdir -p inputs results
sha256sum --check source-sha256.txt
(cd "$CLOCK_MODEL_WORK" && sha256sum --check model-sha256.txt)
"$rscript" scripts/external_clock.R "$root"
"$python" scripts/compare_clock.py
"$python" scripts/design_structures.py
"$python" scripts/refine_structure.py
"$python" scripts/draw_structures.py
"$rscript" scripts/test_matched.R "$root"
"$rscript" scripts/score_matched.R "$CLOCK_MODEL_WORK" fixture/counts.tsv fixture/manifest.tsv results/pair_cli_test
"$rscript" -e 's=read.delim("results/pair_cli_test/paired_donors.tsv"); stopifnot(nrow(s)==4, abs(mean(s$candidate_minus_reference)+14.79577)<1e-4)'
