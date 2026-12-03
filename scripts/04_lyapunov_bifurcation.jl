# ===============================
# Lyapunov spectrum and bifurcation
# diagram in the order of derivation
#
# Both panels come from one sweep: for
# each order the extended system is
# integrated once, the exponents are
# accumulated along the way and the
# local maxima of x1 are collected
# ===============================

include(joinpath(@__DIR__, "..", "src", "system.jl"))
include(joinpath(@__DIR__, "..", "src", "style.jl"))

using LinearAlgebra: qr, diag, Diagonal

# ===============================
# Grid of orders
# ===============================

const ALPHA_MIN = 0.90
const ALPHA_MAX = 1.00
const N_ALPHA   = 600

# ===============================
# Length of each run, transient, and
# retained memory
#
# The memory is shorter than the
# generator's: six hundred orders at
# 1.5 million steps each make the full
# length prohibitive. Truncating
# further does change the fine
# structure of the diagram, so this
# value is a property of the figure and
# not of the generator
# ===============================

const T_RUN     = 1500.0
const T_DISCARD = 300.0
const SWEEP_MEMORY = 2_000

# Interval between reorthonormalizations
const RENORM_TIME = 0.5

# Radius beyond which the orbit is taken to escape
const ESCAPE_RADIUS = 1.0e4

# ===============================
# Variational system
#
# The characteristic is piecewise
# linear, so the Jacobian is constant
# on each domain and it is enough to
# know which one x1 lies in
# ===============================

function jacobian(x1, mu)
    a, b, c, m0, m1 = mu
    m = abs(x1) <= 1 ? m0 : m1
    return @SMatrix [-a*(1 + m)    a     0.0
                      1.0         -1.0   1.0
                      0.0         -b    -c ]
end

# ===============================
# Extended system: the three states
# followed by the nine components of
# the fundamental matrix
# ===============================

function extended_field(w, mu)
    u = SVector(w[1], w[2], w[3])
    phi = SMatrix{3,3,Float64}(w[4],  w[5],  w[6],
                               w[7],  w[8],  w[9],
                               w[10], w[11], w[12])

    du   = vector_field(u, mu)
    dphi = jacobian(u[1], mu) * phi

    return SVector(du[1], du[2], du[3],
                   dphi[1], dphi[2], dphi[3],
                   dphi[4], dphi[5], dphi[6],
                   dphi[7], dphi[8], dphi[9])
end

# ===============================
# Exponents and local maxima, in one
# pass
#
# The extended system is integrated
# with Gruenwald-Letnikov; every
# RENORM_TIME the fundamental matrix is
# factored as QR, the logarithms of the
# diagonal of R are accumulated and the
# matrix is replaced by Q. The
# replacement is impulsive: it changes
# the state, not the history of the
# convolution, so the memory principle
# is preserved (Danca and Kuznetsov,
# 2018).
#
# Only the last terms of the history
# are kept, in a circular buffer: they
# are the only ones the truncated
# convolution reaches
# ===============================

function exponents_and_maxima(mu, alpha, h, steps, memory, discarded,
                              renorm_steps, x0, escape_radius)
    terms = min(memory, steps)
    c     = gl_weights(alpha, terms)

    ha = h^alpha

    # Initial extended state: the states and the identity
    w0 = SVector(x0[1], x0[2], x0[3],
                 1.0, 0.0, 0.0,
                 0.0, 1.0, 0.0,
                 0.0, 0.0, 1.0)

    # Circular history of v = w - w0
    history = fill(zero(SVector{12,Float64}), terms)
    position = 1

    w = w0

    # Accumulated stretching
    s = zeros(3)

    # Local maxima of x1 after the transient
    maxima  = Float64[]
    previous = w0[1]
    current  = w0[1]

    for n in 1:steps
        # Convolution memory, walking the history backwards
        m   = min(n, terms)
        acc = zero(SVector{12,Float64})
        index = position
        for j in 1:m
            acc += c[j] * history[index]
            index = index == 1 ? terms : index - 1
        end

        # Gruenwald-Letnikov step
        v_new = ha * extended_field(w, mu) - acc
        w_new = v_new + w0

        # Divergence: there is no attractor at this order
        if !isfinite(w_new[1]) || abs(w_new[1]) > escape_radius
            return (NaN, NaN, NaN), Float64[]
        end

        position = position == terms ? 1 : position + 1
        history[position] = v_new

        # Local maxima of x1
        following = w_new[1]
        if n > discarded + 1 && current > previous && current >= following
            push!(maxima, current)
        end
        previous = current
        current  = following

        w = w_new

        # Reorthonormalization
        if n % renorm_steps == 0
            phi = [w[4]  w[7]  w[10]
                   w[5]  w[8]  w[11]
                   w[6]  w[9]  w[12]]

            factorization = qr(phi)
            q = Matrix(factorization.Q)
            r = factorization.R

            # Non-negative diagonal of R
            d = Diagonal(sign.(diag(r)))
            q = q * d
            r = d * r

            # Accumulated only after the transient
            if n > discarded
                for k in 1:3
                    s[k] += log(r[k, k])
                end
            end

            # Impulsive replacement: changes the state, not the history
            w = SVector(w[1], w[2], w[3],
                        q[1,1], q[2,1], q[3,1],
                        q[1,2], q[2,2], q[3,2],
                        q[1,3], q[2,3], q[3,3])
            history[position] = w - w0
        end
    end

    elapsed = (steps - discarded) * h
    return (s[1] / elapsed, s[2] / elapsed, s[3] / elapsed), maxima
end

# ===============================
# Execution
#
# Each order is independent of the
# others, so the sweep is spread over
# the available threads. Results are
# written to fixed positions because
# the threads finish out of order
# ===============================

function main()
    steps     = round(Int, T_RUN / H)
    discarded = round(Int, T_DISCARD / H)
    renorm    = round(Int, RENORM_TIME / H)

    @printf("Threads available: %d\n", nthreads())
    @printf("Orders: %d in [%.2f, %.2f]\n", N_ALPHA, ALPHA_MIN, ALPHA_MAX)
    @printf("Steps per order: %d   memory: %d\n\n", steps, SWEEP_MEMORY)

    orders = collect(range(ALPHA_MIN, ALPHA_MAX, length = N_ALPHA))

    lambda = fill(NaN, 3, N_ALPHA)
    maxima_per_order = Vector{Vector{Float64}}(undef, N_ALPHA)

    println("Sweeping")
    @time @threads for i in eachindex(orders)
        values, maxima = exponents_and_maxima(MU, orders[i], H, steps,
                                              SWEEP_MEMORY, discarded, renorm,
                                              X0, ESCAPE_RADIUS)
        lambda[1, i] = values[1]
        lambda[2, i] = values[2]
        lambda[3, i] = values[3]
        maxima_per_order[i] = maxima
    end

    # Flattened for the bifurcation diagram
    order_points = Float64[]
    x_points     = Float64[]
    for i in eachindex(orders)
        for value in maxima_per_order[i]
            push!(order_points, orders[i])
            push!(x_points, value)
        end
    end

    @printf("Points in the bifurcation diagram: %d\n", length(x_points))

    # ---------------------------
    # Figure: the spectrum and the
    # diagram over one axis of abscissas,
    # as panels (a) and (b). Rows 1 and 3
    # hold the panels, rows 2 and 4 their
    # labels, row 0 the legend
    # ---------------------------

    figure = Figure(size = (COLUMN_WIDTH, 1.20 * COLUMN_WIDTH))

    axes_le = Axis(figure[1, 1];
                   ylabel = L"Exponents $\Lambda_i$",
                   xticklabelsvisible = false)

    axes_bif = Axis(figure[3, 1];
                    xlabel = L"Order $\alpha$",
                    ylabel = L"Maxima $x_1^{\max}$")

    panel_label!(figure[2, 1], "(a)")
    panel_label!(figure[4, 1], "(b)")

    linkxaxes!(axes_le, axes_bif)

    # Reference at zero
    hlines!(axes_le, [0.0]; color = INK, linewidth = 0.5, linestyle = :dash)

    lines!(axes_le, orders, lambda[1, :]; color = PALETTE[1],
           linewidth = LINEWIDTH, label = L"\Lambda_1")
    lines!(axes_le, orders, lambda[2, :]; color = PALETTE[2],
           linewidth = LINEWIDTH, label = L"\Lambda_2")
    lines!(axes_le, orders, lambda[3, :]; color = PALETTE[3],
           linewidth = LINEWIDTH, label = L"\Lambda_3")

    scatter!(axes_bif, order_points, x_points;
             color = PALETTE[1],
             markersize = 0.4,
             rasterize = 8)

    # Legend on its own row: inside the axes it falls over the curves
    Legend(figure[0, 1], axes_le;
           orientation = :horizontal,
           framevisible = false,
           patchsize = (16.0, 2.0),
           colgap = 10,
           padding = (0.0, 0.0, 0.0, 2.0))

    rowgap!(figure.layout, 4)

    mkpath(RESULTS_DIR)
    save_figure(manuscript_figure("lyapunov_bifurcation"), figure)

    println("Figure written to $(manuscript_figure("lyapunov_bifurcation"))")

    return nothing
end

main()