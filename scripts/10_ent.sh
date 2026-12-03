#!/usr/bin/env bash
#
# ENT on the sequences of both generators, the pair of trajectories and
# the single-orbit readout, in both of its modes: as bytes over the
# alphabet 0-255, and as individual bits.
#
#   ./scripts/10_ent.sh

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RESULTS="$ROOT/results/comparison"

if ! command -v ent > /dev/null 2>&1; then
    echo "ent not found. It is packaged for most distributions;" >&2
    echo "the sources are at https://www.fourmilab.ch/random/" >&2
    exit 1
fi

for generator in pair single; do
    if [ ! -f "$RESULTS/$generator/sequence.bin" ]; then
        echo "sequence not found: $RESULTS/$generator/sequence.bin" >&2
        echo "run scripts/05_sequences.jl first" >&2
        exit 1
    fi
done

for generator in pair single; do
    SEQUENCE="$RESULTS/$generator/sequence.bin"
    OUTPUT="$RESULTS/$generator"

    echo
    echo "Generator: $generator"

    echo "Byte mode"
    ent "$SEQUENCE" | tee "$OUTPUT/ent_bytes.txt"

    echo
    echo "Bit mode"
    ent -b "$SEQUENCE" | tee "$OUTPUT/ent_bits.txt"
done
