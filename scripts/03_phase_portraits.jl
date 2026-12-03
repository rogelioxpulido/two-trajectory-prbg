# ===============================
# Attractor and time series
#
# One trajectory on the attractor, as a
# two-part figure:
#
#   (a) the attractor in state space,
#       with the equilibria marked and
#       its three projections drawn on
#       the far faces of a box
#   (b) the time series of x1, with the
#       breakpoints x1 = -1 and x1 = 1
#       that bound the regions D-1, D0
#       and D1
#
# Panel (a) shows the two scrolls and
# panel (b) the irregular switching
# between the outer regions
# ===============================

include(joinpath(@__DIR__, "..", "src", "system.jl"))
include(joinpath(@__DIR__, "..", "src", "style.jl"))

# ===============================
# Length of the run and transient
# ===============================

const T_RUN     = 300.0
const T_DISCARD = 100.0

# Colour of this trajectory
const TRAJECTORY_COLOUR = PALETTE[1]

# Thinner than the global LINEWIDTH: at this panel size the orbit
# would otherwise fill the attractor
const ATTRACTOR_LINEWIDTH = 0.4

# The time series keeps the global width
const SERIES_LINEWIDTH = 0.6

# The same opaque greys as the characteristic of the diode, so that
# the regions look the same in both figures
const SHADE_GREY = "#F1F1F1"   # inner region
const BREAK_GREY = "#989898"   # breakpoints

const FIGURE_FILE = manuscript_figure("phase_portraits")

# ===============================
# Point of view of panel (a)
# ===============================

const AZIMUTH         = 1.60π
const ELEVATION       = 0.15π
const PERSPECTIVENESS = 0.35

# ===============================
# The box of panel (a)
#
# The attractor is drawn inside a box
# with thin edges and no grid, and its
# three projections are drawn as
# shadows on the faces of the box that
# lie behind it. Each side of the box
# is BOX_FACTOR times the extent of the
# attractor in that direction: the
# attractor is nearly flat, and with
# the faces close to it the shadows
# fall behind the orbit
# ===============================

const BOX_FACTOR  = 1.75
const EDGE_GREY   = "#9A9A9A"   # edges of the box
const SHADOW_GREY = "#A6A6A6"   # projections on the faces
const EDGE_WIDTH  = 0.6

# ===============================
# The view in state space
#
# The three edges through the corner
# nearest to the viewer are the axes,
# in ink. The other edges of the box
# are drawn thin and grey
# ===============================

function state_space!(position, x1, x2, x3, e1, e2, e3)
    axes = Axis3(position;
                 azimuth   = AZIMUTH,
                 elevation = ELEVATION,
                 perspectiveness = PERSPECTIVENESS,
                 xlabel = L"x_1",
                 ylabel = L"x_2",
                 zlabel = L"x_3",
                 aspect = (1, 1, 1),
                 protrusions = (0, 24, 18, 0),
                 xticks = LinearTicks(3),
                 yticks = LinearTicks(3),
                 zticks = LinearTicks(3),
                 xlabeloffset = 16,
                 ylabeloffset = 30,
                 zlabeloffset = 20,
                 xgridvisible = false,
                 ygridvisible = false,
                 zgridvisible = false,
                 xspinecolor_1 = INK,
                 yspinecolor_1 = INK,
                 zspinecolor_1 = INK,
                 xspinecolor_2 = EDGE_GREY,
                 yspinecolor_2 = EDGE_GREY,
                 zspinecolor_2 = EDGE_GREY,
                 xspinecolor_3 = EDGE_GREY,
                 yspinecolor_3 = EDGE_GREY,
                 zspinecolor_3 = EDGE_GREY,
                 xspinewidth = EDGE_WIDTH,
                 yspinewidth = EDGE_WIDTH,
                 zspinewidth = EDGE_WIDTH)

    u1 = x1[1:STRIDE:end]
    u2 = x2[1:STRIDE:end]
    u3 = x3[1:STRIDE:end]
    n  = length(u1)

    # The box, centred on the attractor
    centre = [(maximum(u) + minimum(u)) / 2 for u in (u1, u2, u3)]
    half   = [BOX_FACTOR * (maximum(u) - minimum(u)) / 2 for u in (u1, u2, u3)]
    low    = centre .- half
    high   = centre .+ half

    # The faces behind the attractor are the ones opposite to the viewer
    face1 = cos(AZIMUTH) > 0 ? low[1] : high[1]
    face2 = sin(AZIMUTH) > 0 ? low[2] : high[2]
    face3 = low[3]

    # Shadows first, so that the orbit is drawn over them
    lines!(axes, u1, u2, fill(face3, n); color = SHADOW_GREY,
           linewidth = ATTRACTOR_LINEWIDTH)
    lines!(axes, u1, fill(face2, n), u3; color = SHADOW_GREY,
           linewidth = ATTRACTOR_LINEWIDTH)
    lines!(axes, fill(face1, n), u2, u3; color = SHADOW_GREY,
           linewidth = ATTRACTOR_LINEWIDTH)

    lines!(axes, u1, u2, u3;
           color = TRAJECTORY_COLOUR,
           linewidth = ATTRACTOR_LINEWIDTH)

    limits!(axes, low[1], high[1], low[2], high[2], low[3], high[3])

    scatter!(axes,
             e1, e2, e3;
             color = EQUILIBRIUM_COLOUR,
             strokecolor = :white,
             strokewidth = 1.0,
             markersize = 6)

    return axes
end

# ===============================
# The time series of x1
#
# The inner region is shaded and the
# breakpoints dashed, beneath the
# series, as in the characteristic of
# the diode
# ===============================

function time_series!(position, t, x1)
    axes = Axis(position;
                xlabel = L"Time $t$",
                ylabel = L"x_1",
                yticks = LinearTicks(3))

    hspan!(axes, -1.0, 1.0; color = SHADE_GREY)
    hlines!(axes, [-1.0, 1.0]; color = BREAK_GREY, linestyle = :dash,
            linewidth = 0.8)

    lines!(axes,
           t[1:STRIDE:end],
           x1[1:STRIDE:end];
           color = TRAJECTORY_COLOUR,
           linewidth = SERIES_LINEWIDTH)

    xlims!(axes, t[1], t[end])

    return axes
end

# ===============================
# Execution
# ===============================

function main()
    steps     = round(Int, T_RUN / H)
    discarded = round(Int, T_DISCARD / H)

    @printf("Steps: %d   memory: %d   order: %.2f\n", steps, MEMORY, ALPHA)

    println("Integrating the trajectory")
    @time v = trajectory(X0, MU, ALPHA, H, steps, MEMORY)

    x = states(v, X0)
    x = x[discarded+1:end, :]

    x1 = @view x[:, 1]
    x2 = @view x[:, 2]
    x3 = @view x[:, 3]

    # Time of each retained sample
    t = (discarded .+ (1:size(x, 1))) .* H

    # The three equilibria, coordinate by coordinate
    origin, outer, inner = equilibria(MU)
    e1 = [origin[1], outer[1], inner[1]]
    e2 = [origin[2], outer[2], inner[2]]
    e3 = [origin[3], outer[3], inner[3]]

    # Number of passages between the outer regions, as a check that
    # the run visits both scrolls several times
    region = [abs(value) <= 1 ? 0 : Int(sign(value)) for value in x1]
    outer_visits = filter(!=(0), region)
    switches = count(k -> outer_visits[k] != outer_visits[k-1],
                     2:length(outer_visits))
    @printf("Switches between the outer regions: %d\n", switches)

    # ---------------------------
    # Figure: rows 1 and 3 hold the
    # panels, rows 2 and 4 their labels
    # ---------------------------

    # Panel (a) takes most of the height, so that the attractor stays
    # large inside its box. The extra space on top keeps the far edge
    # of the box off the border of the figure
    figure = Figure(size = (COLUMN_WIDTH, 1.35 * COLUMN_WIDTH),
                    figure_padding = (4, 4, 4, 10))

    state_space!(figure[1, 1], x1, x2, x3, e1, e2, e3)
    time_series!(figure[3, 1], t, x1)

    panel_label!(figure[2, 1], "(a)")
    panel_label!(figure[4, 1], "(b)")

    rowsize!(figure.layout, 1, Relative(0.68))
    rowgap!(figure.layout, 2)
    rowgap!(figure.layout, 2, 6)

    mkpath(RESULTS_DIR)
    save_figure(FIGURE_FILE, figure)

    println("Figure written to $(FIGURE_FILE)")

    return nothing
end

main()