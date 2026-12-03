# ===============================
# Common style for the figures of the
# manuscript.
#
# Loaded once, before any figure is
# built:
#     include("../src/style.jl")
# ===============================

using CairoMakie
using LaTeXStrings
using MathTeXEngine: texfont

# ===============================
# Appearance of the trajectories
# ===============================

# One colour per trajectory
const PALETTE = ["#1F6FB2",   # blue
                 "#D1562B",   # vermilion
                 "#E3A81C",   # amber
                 "#7B3F8C",   # purple
                 "#5E9E32",   # green
                 "#A62B3C"]   # wine

const EQUILIBRIUM_COLOUR = "#1A1A1A"
const LINEWIDTH          = 1.0
const STRIDE             = 5      # one point in STRIDE is drawn

const INK = "#1A1A1A"

# ===============================
# Widths in points
#
# With pt_per_unit = 1 on saving, the
# figure comes out at its exact size
# and LaTeX does not rescale the type.
#
# Read from the IEEE Access template as
# \the\columnwidth = 242.67355pt and
# \the\textwidth = 505.12177pt. Those
# are TeX points, 1/72.27 inch, while
# Makie writes PostScript points, 1/72
# inch, so both are multiplied by
# 72/72.27
# ===============================

const COLUMN_WIDTH = 242.67355 * 72 / 72.27
const PAGE_WIDTH   = 505.12177 * 72 / 72.27

# ===============================
# Type sizes in points
#
# IEEE Access asks for labels of about
# 8 to 10 pt inside the figures, and
# for the labels of a multipart figure
# in 8 pt, centred below each panel.
# The theme below uses 10 pt for the
# axis labels and 9 pt for the ticks
# and the legend (8 pt in 3D)
# ===============================

const TEXT_SIZE        = 10   # free text placed with text!
const PANEL_LABEL_SIZE = 8    # (a), (b), ... of a multipart figure
const PANEL_LABEL_GAP  = 2    # space between a panel and its label

# ===============================
# Theme
#
# Transparent background: the figure
# takes the colour of the page it is
# placed on
# ===============================

const STYLE = Theme(
    fonts = (; regular     = texfont(:text),
               bold        = texfont(:bold),
               italic      = texfont(:italic),
               bold_italic = texfont(:bolditalic)),
    fontsize        = 10,
    figure_padding  = 8,
    backgroundcolor = :transparent,

    palette = (; color = PALETTE),

    Axis = (
        backgroundcolor = :transparent,
        xgridvisible = false,
        ygridvisible = false,

        # No box: only the left and bottom axes
        topspinevisible   = false,
        rightspinevisible = false,
        leftspinecolor    = INK,
        bottomspinecolor  = INK,
        spinewidth = 1.0,

        # Ticks outwards: without a frame, inward ticks invade the data
        xtickalign = 0,             ytickalign = 0,
        xtickcolor = INK,           ytickcolor = INK,
        xticks = LinearTicks(5),    yticks = LinearTicks(5),
        xticksize = 4.0,            yticksize = 4.0,
        xtickwidth = 1.0,           ytickwidth = 1.0,
        xminorticksvisible = false, yminorticksvisible = false,

        xticklabelsize = 9,         yticklabelsize = 9,
        xlabelsize = 10,            ylabelsize = 10,
        xlabelpadding = 4.0,        ylabelpadding = 4.0,
    ),

    Axis3 = (
        backgroundcolor = :transparent,
        xgridcolor = (:black, 0.10),
        ygridcolor = (:black, 0.10),
        zgridcolor = (:black, 0.10),
        xgridwidth = 0.5, ygridwidth = 0.5, zgridwidth = 0.5,
        xspinewidth = 1.0, yspinewidth = 1.0, zspinewidth = 1.0,
        xypanelcolor = :transparent,
        xzpanelcolor = :transparent,
        yzpanelcolor = :transparent,
        xticks = LinearTicks(4), yticks = LinearTicks(3), zticks = LinearTicks(4),
        xticklabelsize = 8, yticklabelsize = 8, zticklabelsize = 8,
        xlabelsize = 10, ylabelsize = 10, zlabelsize = 10,

        # No fixed protrusions: Makie reserves the margin from the actual
        # labels, which is what keeps them from being clipped
        xlabeloffset = 24, ylabeloffset = 24, zlabeloffset = 30,
    ),

    Lines   = (linewidth = LINEWIDTH,),
    Scatter = (markersize = 8, strokewidth = 0.0),

    Legend = (framevisible = false,
              patchsize = (16.0, 2.0),
              rowgap = 1, colgap = 8,
              labelsize = 9,
              padding = (2.0, 2.0, 1.0, 1.0)),
)

set_theme!(STYLE)

# ===============================
# Saving
# ===============================

save_figure(name, figure) = save(name, figure; pt_per_unit = 1)

# ===============================
# Panel labels
#
# The label of a panel of a multipart
# figure. It takes a cell of its own,
# the one just below the panel, so that
# it never falls over the tick labels
# or the axis label:
#
#     panel_label!(figure[2, 1], "(a)")
# ===============================

function panel_label!(position, text)
    return Label(position, text;
                 fontsize  = PANEL_LABEL_SIZE,
                 color     = INK,
                 tellwidth = false,
                 padding   = (0.0, 0.0, 0.0, PANEL_LABEL_GAP))
end