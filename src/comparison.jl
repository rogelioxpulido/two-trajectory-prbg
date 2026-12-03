# ===============================
# Comparison between the pair of
# trajectories and a single-orbit
# readout.
#
# The single-orbit generator reads the
# first coordinate of the first
# trajectory of the key, mapped onto
# [0,1] with the minimum and the extent
# of the reference orbit:
#
#   s(t) = (x1(t) - min x1) / R1
#
# Everything else is shared with the
# pair: the integrator, the step, the
# memory, the quantization, and the
# instant at which the sequence begins.
# A single coordinate has no stage of
# growth, so it has no transient rule
# of its own: it is read from the
# instant fixed by the pair's rule for
# the same key. The two generators are
# then read over the same samples of
# the same integration, and the
# observable is the only difference
# between them.
# ===============================

include(joinpath(@__DIR__, "system.jl"))

# ===============================
# Output directories
# ===============================

const COMPARISON_DIR = joinpath(RESULTS_DIR, "comparison")
const PAIR_DIR       = joinpath(COMPARISON_DIR, "pair")
const SINGLE_DIR     = joinpath(COMPARISON_DIR, "single")

# ===============================
# Minima of the reference orbit
#
# Written by 01_extents.jl as the
# fourth column of the extents file
# ===============================

function load_minima(file = EXTENTS_FILE)
    isfile(file) || error("extents file not found: $(file). Run 01_extents.jl first.")

    minima = Float64[]
    for line in eachline(file)
        trimmed = strip(line)
        isempty(trimmed)         && continue
        startswith(trimmed, "#") && continue

        fields = split(trimmed)
        length(fields) >= 4 || error("no minima in $(file). Run the updated 01_extents.jl.")
        push!(minima, parse(Float64, fields[4]))
    end

    length(minima) == 3 || error("expected three minima in $(file), found $(length(minima))")
    return minima
end

# ===============================
# Single-orbit readout
#
#   s(t) = (x1(t) - min x1) / R1
#
# With the extent and the minimum of
# the reference orbit, s(t) lies in
# [0,1] on the attractor
# ===============================

function single_readout(v, x0, extent, lowest)
    s = Vector{Float64}(undef, length(v))

    @inbounds for n in eachindex(v)
        s[n] = (v[n][1] + x0[1] - lowest) / extent
    end

    return s
end

# ===============================
# Both readouts of one key
#
# The two trajectories are integrated
# once. The separation d(t) is formed
# exactly as in divergence(), the single
# readout s(t) is taken from the first
# trajectory, and the transient is
# fixed by the pair's rule. The same
# discard applies to both series.
#
# Scripts that already parallelize over
# keys pass parallel = false, as with
# divergence()
# ===============================

function readouts(x10, x20, mu, alpha, h, steps, memory, extents, minima;
                  parallel = true)
    if parallel
        first_task  = @spawn trajectory(x10, mu, alpha, h, steps, memory)
        second_task = @spawn trajectory(x20, mu, alpha, h, steps, memory)

        v1 = fetch(first_task)
        v2 = fetch(second_task)
    else
        v1 = trajectory(x10, mu, alpha, h, steps, memory)
        v2 = trajectory(x20, mu, alpha, h, steps, memory)
    end

    d = separation(v1, x10, v2, x20, extents)
    s = single_readout(v1, x10, extents[1], minima[1])
    n = discard_length(d, h, WINDOW, THRESHOLD)

    return d, s, n
end
