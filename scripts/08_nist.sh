#!/usr/bin/env bash
#
# NIST SP 800-22 on the sequences of both generators: the pair of
# trajectories and the single-orbit readout.
#
# Uses the arcetri/sts build of the suite, which takes command-line
# options instead of the original's menu and runs multithreaded. The -O
# flag selects the legacy report format, which also forces the uniformity
# test back to ten bins, as the standard prescribes.
#
#   STS=/path/to/sts ./scripts/08_nist.sh

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RESULTS="$ROOT/results/comparison"

STS=${STS:-sts}

# Number of sequences and bits per sequence
STREAMS=500
BITS=1000000

if ! command -v "$STS" > /dev/null 2>&1; then
    echo "sts not found. Build it from https://github.com/arcetri/sts" >&2
    echo "and either put it on the PATH or set STS=/path/to/sts" >&2
    exit 1
fi

# Both sequences are checked before either is tested, so that a missing
# one stops the run before hours are spent on the other
for generator in pair single; do
    if [ ! -f "$RESULTS/$generator/sequence.bin" ]; then
        echo "sequence not found: $RESULTS/$generator/sequence.bin" >&2
        echo "run scripts/05_sequences.jl first" >&2
        exit 1
    fi
done

for generator in pair single; do
    SEQUENCE="$RESULTS/$generator/sequence.bin"
    OUTPUT="$RESULTS/$generator/nist"

    mkdir -p "$OUTPUT"

    echo
    echo "Generator: $generator"
    echo "Applying SP 800-22 to $STREAMS sequences of $BITS bits"
    "$STS" -v 1 -i "$STREAMS" -S "$BITS" -I 10 -O -w "$OUTPUT" -F r "$SEQUENCE"

    echo "Report written to $OUTPUT/finalAnalysisReport.txt"
done

echo
echo "Summarize both with: julia scripts/09_nist_table.jl"
