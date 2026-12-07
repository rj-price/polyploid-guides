#!/usr/bin/env bash
#
# The single command that runs everything.
#
#   ./run.sh                      normal run, using config.yaml and samples.csv
#   ./run.sh --test               run on the small simulated dataset instead
#   ./run.sh --resume             carry on from where a failed run stopped
#   ./run.sh --mode align --reference ref.fasta      use the fallback method
#
# Anything else you type is passed straight through to Nextflow.

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"

CONFIG="config.yaml"
SAMPLES="samples.csv"
PROFILE="standard"
EXTRA=()
RUN_TEST=0

say()  { printf '%s\n' "$*"; }
rule() { printf '%s\n' "----------------------------------------------------------------------"; }

fail() {
    printf '\n======================================================================\n' >&2
    printf 'CANNOT START\n' >&2
    printf '======================================================================\n\n' >&2
    printf '%s\n' "$1" >&2
    if [ -n "${2:-}" ]; then
        printf '\nWhat to do about it:\n%s\n' "$2" >&2
    fi
    printf '\n======================================================================\n' >&2
    exit 1
}

# ---- read the arguments ---------------------------------------------------
while [ $# -gt 0 ]; do
    case "$1" in
        --test)    RUN_TEST=1; PROFILE="test"; shift ;;
        --config)  CONFIG="$2"; shift 2 ;;
        --samples) SAMPLES="$2"; EXTRA+=(--samples "$2"); shift 2 ;;
        --profile) PROFILE="$2"; shift 2 ;;
        -h|--help)
            sed -n '2,12p' "$0" | sed 's/^#//; s/^ //'
            exit 0 ;;
        *)         EXTRA+=("$1"); shift ;;
    esac
done

# ---- check the tools are available ---------------------------------------
if ! command -v nextflow >/dev/null 2>&1; then
    fail "Nextflow is not available in this terminal." \
"The project environment is probably not switched on. Run this first:

    conda activate polyploid-guides

Then try ./run.sh again. If that command fails too, the environment has not
been created yet: follow step 3 of SUBMISSION_GUIDE.md."
fi

missing=()
for tool in fastp cutadapt vsearch mafft python; do
    command -v "$tool" >/dev/null 2>&1 || missing+=("$tool")
done
if [ ${#missing[@]} -gt 0 ]; then
    fail "These required programs are not available: ${missing[*]}" \
"The project environment is incomplete or not switched on. Run:

    conda activate polyploid-guides

If that does not fix it, create the environment again:

    conda env create -f environment.yml --force"
fi

# ---- the test dataset -----------------------------------------------------
if [ "$RUN_TEST" -eq 1 ]; then
    CONFIG="test/config.test.yaml"
    SAMPLES="test/samples.test.csv"
    if [ ! -f test/data/SIM1_R1_001.fastq.gz ]; then
        say "Making the simulated test data..."
        python test/simulate_test_data.py --outdir test/data
    fi
fi

# ---- check the inputs before Nextflow starts ------------------------------
[ -f "$CONFIG" ]  || fail "The configuration file '$CONFIG' does not exist." \
    "Check the name. The default is config.yaml in this folder."
[ -f "$SAMPLES" ] || fail "The sample sheet '$SAMPLES' does not exist." \
    "Check the name. The default is samples.csv in this folder."

rule
say "Checking your files before starting..."
rule
python bin/validate_inputs.py --samples "$SAMPLES" --config "$CONFIG"
say ""

# ---- pick a dated output folder ------------------------------------------
HAS_OUTDIR=0
for a in "${EXTRA[@]:-}"; do [ "$a" = "--outdir" ] && HAS_OUTDIR=1; done
if [ "$HAS_OUTDIR" -eq 0 ]; then
    OUTDIR="results/$(date +%Y-%m-%d)"
    if [ "$RUN_TEST" -eq 1 ]; then OUTDIR="results/test_$(date +%Y-%m-%d)"; fi
    EXTRA+=(--outdir "$OUTDIR")
else
    OUTDIR="(as you specified)"
fi

rule
say "Starting the pipeline."
say "  settings from : $CONFIG"
say "  samples from  : $SAMPLES"
say "  results go to : $OUTDIR"
say ""
say "This usually takes a few minutes for a handful of amplicon samples."
say "Leave this window open until it finishes."
rule
say ""

nextflow run . \
    -params-file "$CONFIG" \
    -profile "$PROFILE" \
    "${EXTRA[@]}"
