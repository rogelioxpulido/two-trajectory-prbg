#!/usr/bin/env bash
#
# Builds the TestU01 driver and runs the three batteries on the
# sequences of both generators, the pair of trajectories and the
# single-orbit readout.
#
#   ./scripts/11_testu01.sh
#
# TestU01 is packaged for most distributions. If it was built from
# source, point the compiler at it with
#   CFLAGS="-I$HOME/testu01/include" LDFLAGS="-L$HOME/testu01/lib"

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RESULTS="$ROOT/results/comparison"
DRIVER="$ROOT/scripts/11_testu01.c"
BINARY="$ROOT/results/testu01_driver"

BITS=1000000000

for generator in pair single; do
    if [ ! -f "$RESULTS/$generator/sequence.bin" ]; then
        echo "sequence not found: $RESULTS/$generator/sequence.bin" >&2
        echo "run scripts/05_sequences.jl first" >&2
        exit 1
    fi
done

mkdir -p "$RESULTS"

echo "Building the driver"
cc -O2 -o "$BINARY" "$DRIVER" ${CFLAGS:-} ${LDFLAGS:-} \
   -ltestu01 -lprobdist -lmylib -lm

for generator in pair single; do
    SEQUENCE="$RESULTS/$generator/sequence.bin"
    OUTPUT="$RESULTS/$generator"

    for battery in rabbit alphabit block; do
        echo
        echo "Generator: $generator"
        echo "Running $battery on $BITS bits"
        "$BINARY" "$SEQUENCE" "$BITS" "$battery" | tee "$OUTPUT/testu01_$battery.txt"
    done
done

echo
echo "Outputs written to $RESULTS/pair and $RESULTS/single"
