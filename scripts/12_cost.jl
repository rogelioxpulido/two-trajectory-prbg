# ===============================
# Cost per bit of each generator
#
# Each generator is timed on its own,
# as it would run in practice: the pair
# integrates its two trajectories and
# forms the separation, the single
# orbit integrates one trajectory and
# reads its first coordinate. Both use
# the reference key, the same length of
# run and the same discard, so they
# produce the same number of bits.
#
# Each generator is timed REPEATS times
# after one warm-up run, and the fastest
# time is kept: compilation and other
# load on the machine can only make a
# run slower, never faster. The two
# trajectories of the pair are
# integrated one after the other, on a
# single thread, so that the comparison
# counts work and not the number of
# cores available
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))

# ===============================
# Length of each run and number of
# timed repetitions
# ===============================

const T_RUN   = 600.0
const REPEATS = 5

const COST_FILE = joinpath(COMPARISON_DIR, "cost.txt")

# ===============================
# The two generators, from the key to
# the bytes
# ===============================

function pair_bytes(x10, x20, steps, extents, discarded)
    d = divergence(x10, x20, MU, ALPHA, H, steps, MEMORY, extents;
                   parallel = false)
    return quantize(@view(d[discarded+1:end]), SCALE)
end

function single_bytes(x10, steps, extents, minima, discarded)
    v = trajectory(x10, MU, ALPHA, H, steps, MEMORY)
    s = single_readout(v, x10, extents[1], minima[1])
    return quantize(@view(s[discarded+1:end]), SCALE)
end

# ===============================
# Fastest of several timed runs, after
# a warm-up
# ===============================

function fastest(run, repeats)
    run()

    best = Inf
    for _ in 1:repeats
        best = min(best, @elapsed run())
    end

    return best
end

# ===============================
# Execution
# ===============================

function main()
    steps   = round(Int, T_RUN / H)
    extents = load_extents()
    minima  = load_minima()

    # The two initial conditions of the reference key. The single orbit
    # is its first trajectory (see src/comparison.jl)
    x10, x20 = initial_conditions(X0, EPSILON)

    # The discard of the reference key, fixed by the pair's rule. The
    # single orbit is read from the same instant
    d         = divergence(x10, x20, MU, ALPHA, H, steps, MEMORY, extents)
    discarded = discard_length(d, H, WINDOW, THRESHOLD)
    bits      = 8 * (length(d) - discarded)

    @printf("Run: %.0f time units, %d steps, memory %d\n", T_RUN, steps, MEMORY)
    @printf("Transient discarded: %d steps (t = %.2f)\n", discarded, discarded * H)
    @printf("Bits per run: %d\n", bits)
    @printf("Timed runs per generator: %d, after one warm-up\n\n", REPEATS)

    println("Timing the pair of trajectories")
    t_pair = fastest(() -> pair_bytes(x10, x20, steps, extents, discarded), REPEATS)

    println("Timing the single orbit")
    t_single = fastest(() -> single_bytes(x10, steps, extents, minima, discarded), REPEATS)

    rows = (("pair",   2, t_pair),
            ("single", 1, t_single))

    @printf("\n%-8s %-14s %-12s %-16s\n", "", "integrations", "seconds", "ns per bit")
    for (name, integrations, seconds) in rows
        @printf("%-8s %-14d %-12.3f %-16.2f\n",
                name, integrations, seconds, 1.0e9 * seconds / bits)
    end
    @printf("\nRatio pair / single: %.3f\n", t_pair / t_single)

    mkpath(COMPARISON_DIR)
    open(COST_FILE, "w") do io
        println(io, "# Cost per bit, fastest of $(REPEATS) runs after a warm-up, one thread")
        @printf(io, "# T = %.1f, steps = %d, memory = %d, bits per run = %d\n",
                T_RUN, steps, MEMORY, bits)
        println(io, "# generator  integrations  seconds  ns_per_bit")
        for (name, integrations, seconds) in rows
            @printf(io, "%s %d %.6f %.4f\n",
                    name, integrations, seconds, 1.0e9 * seconds / bits)
        end
    end

    println("Written to $(COST_FILE)")

    return nothing
end

main()
