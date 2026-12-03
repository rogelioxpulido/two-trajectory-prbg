#!/usr/bin/env bash
#
# Builds the TestU01 driver and runs Rabbit and BlockAlphabit on the
# streams written by 14_scale_streams.jl: both generators, one stream per
# quantization scale.
#
#   ./scripts/15_scale_testu01.sh
#
# TestU01 is packaged for most distributions. If it was built from
# source, point the compiler at it with
#   CFLAGS="-I$HOME/testu01/include" LDFLAGS="-L$HOME/testu01/lib"

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RESULTS="$ROOT/results/scale"
DRIVER="$ROOT/scripts/11_testu01.c"
BINARY="$ROOT/results/testu01_driver"

BITS=100000000

# Scales, as in 14_scale_streams.jl
EXPONENTS="14 13 12 11 10 9 8 7 6"

# Every stream is checked before any is tested
for generator in pair single; do
    for exponent in $EXPONENTS; do
        if [ ! -f "$RESULTS/$generator/sequence_1e$exponent.bin" ]; then
            echo "stream not found: $RESULTS/$generator/sequence_1e$exponent.bin" >&2
            echo "run scripts/14_scale_streams.jl first" >&2
            exit 1
        fi
    done
done

echo "Building the driver"
cc -O2 -o "$BINARY" "$DRIVER" ${CFLAGS:-} ${LDFLAGS:-} \
   -ltestu01 -lprobdist -lmylib -lm

for generator in pair single; do
    for exponent in $EXPONENTS; do
        SEQUENCE="$RESULTS/$generator/sequence_1e$exponent.bin"

        for battery in rabbit block; do
            echo "Generator: $generator   scale: 10^$exponent   battery: $battery"
            "$BINARY" "$SEQUENCE" "$BITS" "$battery" \
                > "$RESULTS/$generator/testu01_${battery}_1e$exponent.txt"
        done
    done
done

echo
echo "Outputs written to $RESULTS/pair and $RESULTS/single"
echo "Judge them with: julia scripts/16_scale_breakdown.jl"
