# ===============================
# Characteristic of the Chua diode
#
# The three-segment piecewise-linear
# function f of the first state, with
# the breakpoints x1 = -1 and x1 = 1
# that split the state space into the
# regions D-1, D0 and D1
# ===============================

include(joinpath(@__DIR__, "..", "src", "system.jl"))
include(joinpath(@__DIR__, "..", "src", "style.jl"))

# ===============================
# Plotted interval
#
# The attractor spans about R1 = 5.90
# peak to peak in x1, so +/-3 covers it
# ===============================

const X_LIMIT = 3.0

# The characteristic is a function, not a trajectory, so it is drawn in
# ink and the trajectory colours keep their meaning
const CURVE_COLOUR = INK
const CURVE_WIDTH  = 1.5

# ===============================
# Greys
#
# EPS has no transparency: Cairo
# replaces every translucent object
# with an opaque raster of its bounding
# box on a white ground. These are the
# opaque greys that INK at opacity 0.06
# and 0.45 produces over white, so the
# printed page looks the same and the
# background stays transparent
# ===============================

const SHADE_GREY = "#F1F1F1"   # inner region
const BREAK_GREY = "#989898"   # breakpoints

const FIGURE_FILE = manuscript_figure("chua_characteristic")

# ===============================
# The characteristic
#
# Written out here because the vector
# field computes it inline. It is
# checked against the vector field
# before anything is drawn, so the two
# cannot disagree
# ===============================

characteristic(x, m0, m1) = m1 * x + (m0 - m1) * (abs(x + 1) - abs(x - 1)) / 2

# With x2 = x3 = 0 the first equation gives dx1 = a(-x1 - f(x1)),
# so f(x1) = -x1 - dx1/a
function check_against_field(mu, limit)
    a, _, _, m0, m1 = mu

    for x in range(-limit, limit; length = 601)
        from_field = -x - vector_field(SVector(x, 0.0, 0.0), mu)[1] / a
        if !isapprox(characteristic(x, m0, m1), from_field; atol = 1.0e-12)
            error("the characteristic disagrees with the vector field at x1 = $(x)")
        end
    end

    return nothing
end

# ===============================
# Execution
# ===============================

function main()
    _, _, _, m0, m1 = MU

    check_against_field(MU, X_LIMIT)

    # The function is piecewise linear, so its two breakpoints and the
    # two ends of the interval draw it exactly
    x = [-X_LIMIT, -1.0, 1.0, X_LIMIT]
    y = characteristic.(x, m0, m1)

    @printf("Inner slope m0 = %.2f on |x1| <= 1, outer slope m1 = %.2f\n", m0, m1)
    @printf("f(-1) = %.4f, f(1) = %.4f\n",
            characteristic(-1.0, m0, m1), characteristic(1.0, m0, m1))
    @printf("f(-%.1f) = %.4f, f(%.1f) = %.4f\n",
            X_LIMIT, y[1], X_LIMIT, y[end])

    # ---------------------------
    # Figure
    # ---------------------------

    top = 1.15 * maximum(abs, y)

    # Integer ticks, so that the breakpoints +/-1 are marked on the axis
    ticks = -floor(Int, X_LIMIT):floor(Int, X_LIMIT)

    # Extra room on the right: the last tick label overhangs the axis
    figure = Figure(size = (COLUMN_WIDTH, 0.80 * COLUMN_WIDTH),
                    figure_padding = (8, 14, 8, 8))

    axes = Axis(figure[1, 1];
                xlabel = L"x_1",
                ylabel = L"Characteristic $f(x_1)$",
                xticks = ticks,
                yticks = ticks)

    # Inner region shaded and the breakpoints marked, beneath the curve
    vspan!(axes, -1.0, 1.0; color = SHADE_GREY)
    vlines!(axes, [-1.0, 1.0]; color = BREAK_GREY, linestyle = :dash,
            linewidth = 0.8)

    lines!(axes, x, y; color = CURVE_COLOUR, linewidth = CURVE_WIDTH)

    # Names of the three regions, along the top of the axes
    regions = ((-(1.0 + X_LIMIT) / 2, L"\mathcal{D}_{-1}"),
               (0.0,                  L"\mathcal{D}_{0}"),
               ((1.0 + X_LIMIT) / 2,  L"\mathcal{D}_{1}"))

    for (centre, name) in regions
        text!(axes, centre, top; text = name, align = (:center, :top),
              color = INK, fontsize = TEXT_SIZE)
    end

    xlims!(axes, -X_LIMIT, X_LIMIT)
    ylims!(axes, -top, top)

    mkpath(RESULTS_DIR)
    save_figure(FIGURE_FILE, figure)
    println("\nFigure written to $(FIGURE_FILE)")

    return nothing
end

main()