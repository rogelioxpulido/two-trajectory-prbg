# ===============================
# Neighbouring keys, for the pair of
# trajectories and for the single-orbit
# readout
#
# Every key is integrated once, and the
# two observables are read from the same
# integration over the same window (see
# src/comparison.jl).
#
# The null distribution of each
# generator is built from keys chosen
# independently of one another. A
# correlation coefficient carries no
# absolute scale, so the null is what
# gives the values of the neighbouring
# keys a meaning.
#
# The neighbouring keys differ from the
# reference in one parameter at a time:
#
#   x0      along e1, e2, e3   both
#   alpha                      both
#   epsilon along e1, e2, e3   pair only
#
# The single readout does not depend on
# epsilon, so it has no epsilon family.
#
# For each neighbouring key and each
# generator the script writes the
# Pearson coefficient against the
# reference, its position within the
# null, and the fraction of differing
# bits with its departure from one half.
# It decides nothing: the criteria are
# applied by 13_criteria.jl
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))

using Statistics: cor, mean, std, median, quantile
using Random: MersenneTwister

# ===============================
# Length of each run
# ===============================

const T_RUN = 600.0

# ===============================
# Perturbations: spaced geometrically
# over three decades
# ===============================

const N_NEIGHBOURS = 50
const DELTA_MIN    = 1.0e-15
const DELTA_MAX    = 1.0e-12
const DELTAS       = 10.0 .^ range(log10(DELTA_MIN), log10(DELTA_MAX);
                                   length = N_NEIGHBOURS)

# ===============================
# Unrelated keys: how many, the seed,
# and the half-width of the box
# [-BOX, BOX]^3 their initial
# conditions are drawn from
# ===============================

const N_UNRELATED = 150
const SEED        = 20260925
const BOX         = 0.5

# ===============================
# A key: the two initial conditions and
# the order
# ===============================

struct Key
    x10::Vector{Float64}
    x20::Vector{Float64}
    alpha::Float64
end

key_of(x0, epsilon, alpha) = Key(initial_conditions(x0, epsilon)..., alpha)

# ===============================
# The families of neighbouring keys
#
# Each entry carries the name used for
# its output file and whether the
# single readout is defined for it
# ===============================

unit(j) = [i == j ? 1.0 : 0.0 for i in 1:3]

function families(deltas)
    list = Tuple{String,Bool,Vector{Key}}[]

    for j in 1:3
        keys = [key_of(X0 .+ delta .* unit(j), EPSILON, ALPHA) for delta in deltas]
        push!(list, ("x0_e$(j)", true, keys))
    end

    keys = [key_of(X0, EPSILON, ALPHA + delta) for delta in deltas]
    push!(list, ("alpha", true, keys))

    for j in 1:3
        keys = [key_of(X0, EPSILON .+ delta .* unit(j), ALPHA) for delta in deltas]
        push!(list, ("epsilon_e$(j)", false, keys))
    end

    return list
end

function unrelated_keys(seed, count, box)
    generator = MersenneTwister(seed)
    return [key_of(box .* (2.0 .* rand(generator, 3) .- 1.0), EPSILON, ALPHA)
            for _ in 1:count]
end

# ===============================
# Both readouts of a set of keys
#
# Spread over the threads by key, so
# each integration runs on one thread
# ===============================

function readouts_of(keys, steps, extents, minima)
    d = Vector{Vector{Float64}}(undef, length(keys))
    s = Vector{Vector{Float64}}(undef, length(keys))
    n = zeros(Int, length(keys))

    @threads for i in eachindex(keys)
        d[i], s[i], n[i] = readouts(keys[i].x10, keys[i].x20, MU, keys[i].alpha,
                                    H, steps, MEMORY, extents, minima;
                                    parallel = false)
    end

    return d, s, n
end

# ===============================
# Pearson coefficient over the common
# window: the longer of the two
# transients is discarded from both
# ===============================

function correlation(a, na, b, nb)
    start = max(na, nb)
    return cor(@view(a[start+1:end]), @view(b[start+1:end])), start, length(a) - start
end

function null_distribution(series, n)
    r = Float64[]
    for i in 1:(length(series) - 1)
        for j in (i + 1):length(series)
            value, _, _ = correlation(series[i], n[i], series[j], n[j])
            push!(r, value)
        end
    end
    return r
end

# Fraction of unrelated pairs whose |r| is at least as large
p_value(null, r) = count(≥(abs(r)), abs.(null)) / length(null)

# ===============================
# Fraction of differing bits
#
# Over the same common window, so that
# misalignment is not what produces the
# disagreement. Under independence the
# fraction is 1/2 with deviation
# 1/(2 sqrt(m)) over m bits, and the
# departure is reported in units of
# that deviation
# ===============================

function differing_fraction(a, na, b, nb, scale)
    start = max(na, nb)

    bytes_a = quantize(@view(a[start+1:end]), scale)
    bytes_b = quantize(@view(b[start+1:end]), scale)

    differing = 0
    for i in eachindex(bytes_a, bytes_b)
        differing += count_ones(bytes_a[i] ⊻ bytes_b[i])
    end

    m        = 8 * length(bytes_a)
    fraction = differing / m
    z        = (fraction - 0.5) / (0.5 / sqrt(m))

    return fraction, z
end

# ===============================
# Writing
# ===============================

function write_null(file, null)
    open(file, "w") do io
        println(io, "# r of each pair of unrelated keys")
        for value in null
            @printf(io, "%+.8f\n", value)
        end
    end
    return nothing
end

function write_family(file, deltas, rows)
    open(file, "w") do io
        println(io, "# delta  t_discarded  samples  r  p  fraction  z")
        for i in eachindex(deltas)
            row = rows[i]
            @printf(io, "%.6e %.6f %d %+.8f %.6f %.8f %+.4f\n",
                    deltas[i], row.t, row.samples, row.r, row.p,
                    row.fraction, row.z)
        end
    end
    return nothing
end

# ===============================
# One family against the reference
# ===============================

function compare_family(reference, n_ref, series, n, null)
    rows = Vector{NamedTuple}(undef, length(series))

    for i in eachindex(series)
        r, start, samples = correlation(reference, n_ref, series[i], n[i])
        fraction, z = differing_fraction(reference, n_ref, series[i], n[i], SCALE)
        rows[i] = (t = start * H, samples = samples, r = r,
                   p = p_value(null, r), fraction = fraction, z = z)
    end

    return rows
end

function summary(name, rows, null)
    band     = (quantile(null, 0.025), quantile(null, 0.975))
    outside  = count(row -> !(band[1] <= row.r <= band[2]), rows)
    above_2  = count(row -> abs(row.z) > 2, rows)

    @printf("  %-14s outside the 95%% band: %2d of %d   |z| > 2: %2d   median p %.3f\n",
            name, outside, length(rows), above_2, median([row.p for row in rows]))

    return nothing
end

# ===============================
# Execution
# ===============================

function main()
    steps   = round(Int, T_RUN / H)
    extents = load_extents()
    minima  = load_minima()

    @printf("Threads available: %d\n", nthreads())
    @printf("Extents: R = (%.6f, %.6f, %.6f)\n", extents[1], extents[2], extents[3])
    @printf("Minimum of x1: %.6f\n", minima[1])
    @printf("Run: %.0f time units, %d steps, memory %d\n", T_RUN, steps, MEMORY)
    @printf("Unrelated keys: %d in [-%.2f, %.2f]^3, seed %d\n", N_UNRELATED, BOX, BOX, SEED)
    @printf("Neighbouring keys: %d per family, delta in [%.1e, %.1e]\n\n",
            N_NEIGHBOURS, DELTA_MIN, DELTA_MAX)

    mkpath(PAIR_DIR)
    mkpath(SINGLE_DIR)

    # ---------------------------
    # Reference and unrelated keys
    # ---------------------------

    keys = [key_of(X0, EPSILON, ALPHA)]
    append!(keys, unrelated_keys(SEED, N_UNRELATED, BOX))

    println("Integrating the reference and the unrelated keys")
    @time d_far, s_far, n_far = readouts_of(keys, steps, extents, minima)

    # Runs that did not stay bounded are dropped rather than allowed to
    # contaminate the null
    bounded = [isfinite(maximum(series)) for series in d_far]
    if !all(bounded)
        @printf("Unbounded runs discarded: %d of %d\n", count(.!bounded), length(bounded))
        d_far = d_far[bounded]
        s_far = s_far[bounded]
        n_far = n_far[bounded]
    end

    d_ref, s_ref, n_ref = d_far[1], s_far[1], n_far[1]

    @printf("\nReference: transient %d steps (t = %.2f), %d samples\n",
            n_ref, n_ref * H, length(d_ref) - n_ref)
    @printf("  d(t) in [%.6f, %.6f]\n",
            minimum(@view d_ref[n_ref+1:end]), maximum(@view d_ref[n_ref+1:end]))
    @printf("  s(t) in [%.6f, %.6f]\n",
            minimum(@view s_ref[n_ref+1:end]), maximum(@view s_ref[n_ref+1:end]))

    # ---------------------------
    # Null distributions and the
    # effective number of samples
    # ---------------------------

    null_pair   = null_distribution(d_far, n_far)
    null_single = null_distribution(s_far, n_far)

    samples = length(d_ref) - n_ref

    println("\nNull distributions ($(length(null_pair)) pairs each)")
    for (name, null) in (("pair", null_pair), ("single", null_single))
        effective = 1.0 / std(null)^2
        @printf("  %-7s r: mean %+.6f, deviation %.6f   |r|: median %.6f, 95%% %.6f\n",
                name, mean(null), std(null), median(abs.(null)),
                quantile(abs.(null), 0.95))
        @printf("          effective samples %.0f (one every %.2f time units)\n",
                effective, samples * H / effective)
    end

    write_null(joinpath(PAIR_DIR, "null.txt"), null_pair)
    write_null(joinpath(SINGLE_DIR, "null.txt"), null_single)

    # The reference and unrelated series are no longer needed
    d_far = nothing
    s_far = nothing

    # ---------------------------
    # Families of neighbouring keys,
    # one at a time, so that only one
    # family is held in memory
    # ---------------------------

    for (name, has_single, family) in families(DELTAS)
        println("\nFamily $(name)")
        @time d, s, n = readouts_of(family, steps, extents, minima)

        rows = compare_family(d_ref, n_ref, d, n, null_pair)
        write_family(joinpath(PAIR_DIR, "neighbours_$(name).txt"), DELTAS, rows)
        summary("pair", rows, null_pair)

        if has_single
            rows = compare_family(s_ref, n_ref, s, n, null_single)
            write_family(joinpath(SINGLE_DIR, "neighbours_$(name).txt"), DELTAS, rows)
            summary("single", rows, null_single)
        end
    end

    println("\nResults written to $(COMPARISON_DIR)")

    return nothing
end

main()
