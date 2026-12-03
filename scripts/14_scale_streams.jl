# ===============================
# Streams of both generators at
# coarser quantization scales
#
# The bytes are k = floor(S d) mod 256,
# so the scale S decides which digits
# of the observable become bits: at
# S = 10^14 the twelfth to fourteenth,
# at S = 10^6 the fourth to sixth.
#
# The reference key is integrated once,
# and both readouts are quantized at
# every scale from the same samples,
# with the same discard. Each stream
# holds 10^8 bits. The batteries are
# applied by 15_scale_testu01.sh and
# judged by 16_scale_breakdown.jl
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))

# ===============================
# Scales, one per decade, from the
# generator's own scale downwards
# ===============================

const EXPONENTS = 14:-1:6

# ===============================
# Length of each stream and of the run
#
# The run is long enough to hold the
# bytes of one stream after the
# transient is discarded
# ===============================

const BYTES = 12_500_000
const T_RUN = 13_000.0

const SCALE_DIR = joinpath(RESULTS_DIR, "scale")

stream_file(generator, exponent) =
    joinpath(SCALE_DIR, generator, "sequence_1e$(exponent).bin")

# ===============================
# Execution
# ===============================

function main()
    steps   = round(Int, T_RUN / H)
    extents = load_extents()
    minima  = load_minima()

    @printf("Threads available: %d\n", nthreads())
    @printf("Key: x0 = (%.1f, %.1f, %.1f), epsilon = %.1e, alpha = %.2f\n",
            X0[1], X0[2], X0[3], EPSILON[1], ALPHA)
    @printf("Run: %.0f time units, %d steps, memory %d\n", T_RUN, steps, MEMORY)
    @printf("Scales: 10^%d to 10^%d, %d bits per stream\n\n",
            first(EXPONENTS), last(EXPONENTS), 8 * BYTES)

    x10, x20 = initial_conditions(X0, EPSILON)

    println("Integrating the pair of trajectories")
    @time d, s, discarded = readouts(x10, x20, MU, ALPHA, H, steps,
                                     MEMORY, extents, minima)

    @printf("\nTransient discarded: %d steps (t = %.2f), for both readouts\n",
            discarded, discarded * H)

    available = length(d) - discarded
    if available < BYTES
        @printf("Not enough samples: %d available, %d required. Increase T_RUN.\n",
                available, BYTES)
        return nothing
    end

    series = (("pair", @view(d[discarded+1:discarded+BYTES])),
              ("single", @view(s[discarded+1:discarded+BYTES])))

    for (generator, values) in series
        mkpath(joinpath(SCALE_DIR, generator))

        println("\nGenerator: $(generator)")
        for exponent in EXPONENTS
            bytes = quantize(values, 10.0^exponent)
            write(stream_file(generator, exponent), bytes)
            @printf("  10^%-3d mean of the bytes %.4f\n",
                    exponent, sum(Int.(bytes)) / length(bytes))
        end
    end

    println("\nStreams written to $(SCALE_DIR)")

    return nothing
end

main()
