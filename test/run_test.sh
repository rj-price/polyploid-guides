#!/usr/bin/env bash
#
# End-to-end test: build the simulated dataset, run the whole pipeline over it,
# then assert the result matches the designed truth.
#
#   ./test/run_test.sh
#
# Exits non-zero if any check fails.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

OUTDIR="results/test_run"

echo "=== 1/4  Unit tests: ploidy maths, PAM motifs, PAM geometry ==========="
python test/test_units.py

echo
echo "=== 2/4  Building the simulated dataset ==============================="
python test/simulate_test_data.py --outdir test/data

echo
echo "=== 3/4  Running the pipeline ========================================="
rm -rf "$OUTDIR"
./run.sh --test --outdir "$OUTDIR" "$@"

echo
echo "=== 4/4  Checking the results against the known truth ================="
python test/check_results.py --outdir "$OUTDIR" --truth test/expected_truth.json
