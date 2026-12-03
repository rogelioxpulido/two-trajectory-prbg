# ===============================
# Attractor extents
#
# R_j is the peak-to-peak extent of
# coordinate x_j on the attractor. It
# is estimated once here, from a single
# reference orbit, and read from
# results/extents.txt by every script
# that forms a separation. Estimating
# it from the two trajectories that
# generate a sequence would make the
# generator non-causal.
#
# Two points on the attractor cannot
# differ by more than R_j along j, so
# with converged extents the observable
# satisfies d(t) in [0,1]. Convergence
# is what makes that true, and it is
# checked rather than assumed: the
# extents over the first half of the
# run are compared with those over the
# whole, and the growth between them
# must be below TOLERANCE.
#
# The minimum of each coordinate is
# written beside its extent. The
# single-orbit readout of the
# comparison maps x_1 onto [0,1] with
# it, and taking it from the same
# reference orbit keeps one source for
# every normalizing constant. Its
# convergence follows from that of the
# extent: the maximum can only grow and
# the minimum only fall, so the growth
# of R_j bounds the change of either
# ===============================

include(joinpath(@__DIR__, "..", "src", "system.jl"))

# ===============================
# Reference orbit
#
# The first trajectory of the key,
# which starts at X0 - EPSILON/2, so
# that no constant enters here that is
# not already part of the generator. It
# is also the orbit the single-orbit
# readout reads
# ===============================

const T_REFERENCE = 125_500.0
const T_DISCARD   = 200.0

const TOLERANCE = 1.0e-3

# ===============================
# Extents of a set of samples
# ===============================

function extents_of(x)
    r = zeros(3)
    for j in 1:3
        column = @view x[:, j]
        r[j] = maximum(column) - minimum(column)
    end
    return r
end

# ===============================
# Execution
# ===============================

function main()
    steps      = round(Int, T_REFERENCE / H)
    discarded  = round(Int, T_DISCARD / H)

    # First trajectory of the key
    x10, _ = initial_conditions(X0, EPSILON)

    @printf("Threads available: %d\n", nthreads())
    @printf("Key: x0 = (%.1f, %.1f, %.1f), epsilon = %.1e, alpha = %.2f\n",
            X0[1], X0[2], X0[3], EPSILON[1], ALPHA)
    @printf("Reference orbit: the first trajectory, from x0 - epsilon/2\n")
    @printf("Steps: %d   memory: %d   step size: %g\n", steps, MEMORY, H)
    @printf("Transient discarded: %d steps (t = %.1f)\n\n", discarded, T_DISCARD)

    println("Integrating the reference orbit")
    @time v = trajectory(x10, MU, ALPHA, H, steps, MEMORY)

    x = states(v, x10)
    x = x[discarded+1:end, :]

    # Extents over the first half and over the whole retained orbit.
    # The second can only exceed the first, so their ratio measures
    # how much the estimate is still growing
    half = length(axes(x, 1)) ÷ 2

    r_half = extents_of(@view x[1:half, :])
    r_full = extents_of(x)

    # Minimum of each coordinate over the whole retained orbit
    lowest = [minimum(@view x[:, j]) for j in 1:3]

    growth = (r_full .- r_half) ./ r_full

    @printf("\n%-6s %-14s %-14s %-12s\n", "j", "first half", "whole run", "growth")
    for j in 1:3
        @printf("%-6d %-14.6f %-14.6f %-12.2e\n", j, r_half[j], r_full[j], growth[j])
    end

    converged = all(growth .< TOLERANCE)

    if converged
        @printf("\nConverged: every extent grew by less than %.0e\n", TOLERANCE)
    else
        @printf("\nNOT converged: some extent grew by more than %.0e.\n", TOLERANCE)
        println("Increase T_REFERENCE and run again. The extents are not written.")
        return nothing
    end

    mkpath(RESULTS_DIR)

    open(EXTENTS_FILE, "w") do file
        println(file, "# Attractor extents R_j = max x_j - min x_j (peak to peak)")
        println(file, "# Reference orbit: first trajectory of the key x0 = $(X0), epsilon = $(EPSILON),")
        println(file, "# alpha = $(ALPHA), started at x0 - epsilon/2; h = $(H), memory = $(MEMORY)")
        @printf(file, "# T = %.1f, transient discarded = %.1f, tolerance = %.0e\n",
                T_REFERENCE, T_DISCARD, TOLERANCE)
        println(file, "# j  R_j  growth  min_j")

        # R_j and min_j are written in the shortest form that reads back
        # as exactly the same double. Rounded constants would let the
        # normalized readouts leave [0,1] by the rounding error
        for j in 1:3
            println(file, j, " ", string(r_full[j]), " ",
                    @sprintf("%.3e", growth[j]), " ", string(lowest[j]))
        end
    end

    @printf("\nMinima: (%.6f, %.6f, %.6f)\n", lowest[1], lowest[2], lowest[3])
    println("Extents and minima written to $(EXTENTS_FILE)")

    return nothing
end

main()