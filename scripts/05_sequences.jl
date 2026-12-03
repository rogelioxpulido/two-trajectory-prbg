# ===============================
# Generation of the bit sequences
#
# The two trajectories of the key are
# integrated once. Two observables are
# read from them over the same window:
# the separation d(t) between the two
# trajectories, and the single-orbit
# readout s(t) of the first one (see
# src/comparison.jl). The transient is
# fixed by the pair's rule and
# discarded from both, and each series
# is quantized into bytes.
#
# The length is a parameter, so the
# same script produces short runs and
# the long runs submitted to the test
# suites:
#
#     julia 05_sequences.jl
#     julia 05_sequences.jl 600 0
#
# with the arguments being the total
# time and the number of bytes to
# write, zero meaning all of them
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))

# ===============================
# Length of the run
#
# The default time suffices for 10^9
# bits once the transient is discarded
# ===============================

const T_DEFAULT     = 125_500.0
const BYTES_DEFAULT = 125_000_000

const PAIR_FILE   = joinpath(PAIR_DIR, "sequence.bin")
const SINGLE_FILE = joinpath(SINGLE_DIR, "sequence.bin")

# ===============================
# Description of a retained series
# ===============================

function describe(name, series)
    @printf("  %-7s in [%.6f, %.6f], mean %.6f\n",
            name, minimum(series), maximum(series), sum(series) / length(series))
    return nothing
end

# ===============================
# Quantization and writing
# ===============================

function write_sequence(file, series, count)
    bytes = quantize(@view(series[1:count]), SCALE)

    mkpath(dirname(file))
    write(file, bytes)

    @printf("  %d bytes (%d bits), mean of the bytes %.4f (127.5 expected)\n",
            length(bytes), 8 * length(bytes), sum(Int.(bytes)) / length(bytes))
    println("  written to $(file)")

    return nothing
end

# ===============================
# Execution
# ===============================

function main(args)
    total_time = length(args) >= 1 ? parse(Float64, args[1]) : T_DEFAULT
    target     = length(args) >= 2 ? parse(Int, args[2])     : BYTES_DEFAULT

    steps   = round(Int, total_time / H)
    extents = load_extents()
    minima  = load_minima()

    @printf("Threads available: %d\n", nthreads())
    @printf("Extents: R = (%.6f, %.6f, %.6f)\n", extents[1], extents[2], extents[3])
    @printf("Minimum of x1: %.6f\n", minima[1])
    @printf("Key: x0 = (%.1f, %.1f, %.1f), epsilon = %.1e, alpha = %.2f\n",
            X0[1], X0[2], X0[3], EPSILON[1], ALPHA)
    @printf("Steps: %d   memory: %d   step size: %g\n\n", steps, MEMORY, H)

    println("Integrating the pair of trajectories")
    x10, x20 = initial_conditions(X0, EPSILON)
    @time d, s, discarded = readouts(x10, x20, MU, ALPHA, H, steps,
                                     MEMORY, extents, minima)

    @printf("\nSaturation level of d(t): %.6f\n", saturation_level(d))
    @printf("Transient discarded: %d steps  (t = %.2f), for both readouts\n",
            discarded, discarded * H)

    d_kept = @view d[discarded+1:end]
    s_kept = @view s[discarded+1:end]

    @printf("Usable samples: %d\n", length(d_kept))
    describe("d(t)", d_kept)
    describe("s(t)", s_kept)

    # With converged extents and minima both readouts lie in [0,1]. A value
    # outside means the reference orbit was too short
    if maximum(d_kept) > 1.0
        @printf("\nWARNING: d(t) exceeded 1 by %.2e.\n", maximum(d_kept) - 1.0)
        println("Re-run 01_extents.jl with a longer reference orbit.")
    end
    if minimum(s_kept) < 0.0 || maximum(s_kept) > 1.0
        @printf("\nWARNING: s(t) left [0,1], range [%.3e, %.6f].\n",
                minimum(s_kept), maximum(s_kept))
        println("Re-run 01_extents.jl with a longer reference orbit.")
    end

    written = target == 0 ? length(d_kept) : target

    if length(d_kept) < written
        @printf("\nNot enough samples: %d available, %d required. Increase the time.\n",
                length(d_kept), written)
        return nothing
    end

    println("\nPair of trajectories, d(t)")
    write_sequence(PAIR_FILE, d_kept, written)

    println("\nSingle orbit, s(t)")
    write_sequence(SINGLE_FILE, s_kept, written)

    return nothing
end

main(ARGS)
