# ===============================
# The fractional-order Chua system,
# its numerical solution, and the
# observable read out from a pair of
# trajectories.
#
# This file holds the only definition
# of the integrator. Every script
# includes it, so that no two of them
# can drift apart
# ===============================

using Base.Threads
using StaticArrays
using Printf

include(joinpath(@__DIR__, "parameters.jl"))

# ===============================
# Vector field
#
# Classical Chua oscillator with the
# three-segment piecewise-linear diode
# ===============================

function vector_field(x, mu)
    # System states
    x1, x2, x3 = x

    # System parameters
    a, b, c, m0, m1 = mu

    # Piecewise-linear characteristic of the Chua diode
    fx = m1 * x1 + (m0 - m1) * (abs(x1 + 1) - abs(x1 - 1)) / 2

    # Equations
    dx1 = a * (x2 - x1 - fx)
    dx2 = x1 - x2 + x3
    dx3 = -b * x2 - c * x3

    return SVector(dx1, dx2, dx3)
end

# ===============================
# Equilibria
#
# The outer pair and the origin. Used
# only to mark them on the figures
# ===============================

function equilibria(mu)
    a, b, c, m0, m1 = mu

    k  = (m1 - m0) / (b + m1 * (b + c))
    xe = SVector(k * (b + c), k * c, -k * b)

    return (zero(SVector{3,Float64}), xe, -xe)
end

# ===============================
# The two initial conditions of a key
#
# The pair is centred on x0 and
# separated by epsilon:
#
#   x1(0) = x0 - epsilon/2
#   x2(0) = x0 + epsilon/2
#
# so that changing any component of the
# key, x0 or epsilon, moves both
# trajectories. This is the only place
# where the pair is formed from the key
# ===============================

initial_conditions(x0, epsilon) = (x0 .- epsilon ./ 2, x0 .+ epsilon ./ 2)

# ===============================
# Binomial coefficients of the
# Gruenwald-Letnikov scheme
#
#   c0 = 1,   cj = cj-1 (1 - (1+alpha)/j)
#
# They decay as j^(-1-alpha). The array
# holds c1 onwards, which is what the
# convolution needs
# ===============================

function gl_weights(alpha, terms)
    c = Vector{Float64}(undef, terms)
    c[1] = 1.0 - (1.0 + alpha)
    for j in 2:terms
        c[j] = c[j-1] * (1.0 - (1.0 + alpha) / j)
    end
    return c
end

# ===============================
# Numerical solution
#
# The scheme advances v = x - x0, the
# correction that brings the
# Gruenwald-Letnikov operator to its
# Caputo form. Only v is kept; the
# state is recovered as v + x0
# ===============================

function trajectory(x0, mu, alpha, h, steps, memory)
    terms = min(memory, steps)
    c     = gl_weights(alpha, terms)

    ha  = h^alpha
    x0s = SVector{3}(x0)

    v = Vector{SVector{3,Float64}}(undef, steps + 1)
    v[1] = zero(SVector{3,Float64})

    for n in 1:steps
        # Memory: the last min(n, terms) terms of the convolution
        m   = min(n, terms)
        acc = zero(SVector{3,Float64})
        @inbounds for j in 1:m
            acc += c[j] * v[n - j + 1]
        end

        # Gruenwald-Letnikov step
        @inbounds v[n+1] = ha * vector_field(v[n] + x0s, mu) - acc
    end

    return v
end

# ===============================
# The trajectory as an (N+1) x 3
# matrix of states, for the figures
# ===============================

function states(v, x0)
    x0s = SVector{3}(x0)
    x   = zeros(length(v), 3)

    @inbounds for n in eachindex(v)
        y = v[n] + x0s
        x[n, 1] = y[1]
        x[n, 2] = y[2]
        x[n, 3] = y[3]
    end

    return x
end

# ===============================
# Separation
#
# The normalization divides each
# coordinate by the extent of the
# attractor along it. The additive
# terms cancel on subtraction and only
# the scale factor remains, so that
#
#   d(t) = max_j |x1j - x2j| / Rj
#
# the weighted Chebyshev distance.
# With R the peak-to-peak extents, no
# pair of points on the attractor can
# differ by more than Rj along j, so
# d(t) lies in [0, 1]
# ===============================

function separation(v1, x10, v2, x20, extents)
    n_total = length(v1)
    d       = Vector{Float64}(undef, n_total)

    u1 = SVector{3}(x10)
    u2 = SVector{3}(x20)

    @inbounds for n in 1:n_total
        y1 = v1[n] + u1
        y2 = v2[n] + u2

        best = 0.0
        for j in 1:3
            val = abs(y1[j] - y2[j]) / extents[j]
            val > best && (best = val)
        end
        d[n] = best
    end

    return d
end

# ===============================
# The two trajectories of a key and
# the separation between them.
#
# They are independent of one another,
# so spreading them over two threads
# changes neither one's arithmetic.
# Scripts that already parallelize over
# keys pass parallel = false, to avoid
# nesting one level of threading inside
# another
# ===============================

function divergence(x10, x20, mu, alpha, h, steps, memory, extents; parallel = true)
    if parallel
        first_task  = @spawn trajectory(x10, mu, alpha, h, steps, memory)
        second_task = @spawn trajectory(x20, mu, alpha, h, steps, memory)

        v1 = fetch(first_task)
        v2 = fetch(second_task)
    else
        v1 = trajectory(x10, mu, alpha, h, steps, memory)
        v2 = trajectory(x20, mu, alpha, h, steps, memory)
    end

    return separation(v1, x10, v2, x20, extents)
end

# ===============================
# Length of the transient
#
# The saturation level is estimated
# from the last third of the run, and
# the sequence begins at the first
# instant at which the moving average
# of d(t) reaches a given fraction of it
# ===============================

function saturation_level(d)
    first_index = (2 * length(d)) ÷ 3
    tail        = @view d[first_index:end]
    return sum(tail) / length(tail)
end

function transient_length(d, level, window_samples, threshold)
    acc = sum(@view d[1:window_samples])

    if acc / window_samples >= threshold * level
        return window_samples
    end

    for n in (window_samples + 1):length(d)
        acc += d[n] - d[n - window_samples]
        if acc / window_samples >= threshold * level
            return n
        end
    end

    return length(d)
end

function discard_length(d, h, window, threshold)
    level          = saturation_level(d)
    window_samples = round(Int, window / h)
    return transient_length(d, level, window_samples, threshold)
end

# ===============================
# Quantization
#
#   k = floor(scale * d) mod 256
# ===============================

quantize(d, scale) = UInt8.(mod.(floor.(Int, scale .* d), 256))

# ===============================
# Attractor extents
#
# Written by 01_extents.jl, read by
# everything that forms a separation
# ===============================

function load_extents(file = EXTENTS_FILE)
    isfile(file) || error("extents file not found: $(file). Run 01_extents.jl first.")

    extents = Float64[]
    for line in eachline(file)
        trimmed = strip(line)
        isempty(trimmed)         && continue
        startswith(trimmed, "#") && continue
        push!(extents, parse(Float64, split(trimmed)[2]))
    end

    length(extents) == 3 || error("expected three extents in $(file), found $(length(extents))")
    return extents
end