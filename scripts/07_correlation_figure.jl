# ===============================
# Distribution of the Pearson
# coefficient over the pairs of
# unrelated keys, with the values
# obtained from the neighbouring keys
# marked below it, one row per family.
#
# One multipart figure, one panel per
# generator, stacked so that both share
# the same horizontal axis:
#
#   (a) pair of trajectories, d(t)
#   (b) single orbit, s(t)
#
# The shaded band is the central 95 per
# cent of each generator's own null,
# drawn through the histogram and the
# rows of its panel, so that the eye
# compares against one reference
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))
include(joinpath(@__DIR__, "..", "src", "style.jl"))

using Statistics: quantile

# ===============================
# Families, in the order of the rows
# from top to bottom, with the label
# of each row. The single readout does
# not depend on epsilon, so it has no
# epsilon rows
# ===============================

const FAMILIES = [
    ("x0_e1",      L"u_0 + \delta e_1"),
    ("x0_e2",      L"u_0 + \delta e_2"),
    ("x0_e3",      L"u_0 + \delta e_3"),
    ("alpha",      L"\alpha + \delta"),
    ("epsilon_e1", L"\varepsilon + \delta e_1"),
    ("epsilon_e2", L"\varepsilon + \delta e_2"),
    ("epsilon_e3", L"\varepsilon + \delta e_3"),
]

const GENERATORS = (("pair",   PAIR_DIR,   FAMILIES,      "(a)"),
                    ("single", SINGLE_DIR, FAMILIES[1:4], "(b)"))

const FIGURE_FILE = manuscript_figure("correlation", COMPARISON_DIR)

# Number of histogram bins
const N_BINS = 24

# Height of each histogram and of each row of a strip, in points
const HISTOGRAM_HEIGHT = 120.0
const ROW_HEIGHT       = 14.0

# One colour for the unrelated keys and another for the neighbouring
# ones, the same two that identify the trajectories elsewhere
const NULL_COLOUR      = PALETTE[1]
const NEIGHBOUR_COLOUR = PALETTE[2]

# ===============================
# One column of a text file whose
# headers are marked with #
# ===============================

function read_column(file, column)
    isfile(file) || error("file not found: $(file). Run 06_neighbouring_keys.jl first.")

    values = Float64[]

    for line in eachline(file)
        trimmed = strip(line)
        isempty(trimmed)         && continue
        startswith(trimmed, "#") && continue
        push!(values, parse(Float64, split(trimmed)[column]))
    end

    return values
end

# ===============================
# The data of one generator: its null
# and the r of each family
# ===============================

function generator_data(directory, families)
    null = read_column(joinpath(directory, "null.txt"), 1)
    rows = [read_column(joinpath(directory, "neighbours_$(name).txt"), 4)
            for (name, _) in families]
    return null, rows
end

# Height of the strip of rows of one panel
strip_height(families) = ROW_HEIGHT * (length(families) + 1)

# ===============================
# The panel of one generator, built in
# its own sub-layout
#
# The rows are placed at -1, -2, ...
# from the top, so that the first
# family is the one nearest to the
# histogram. Only the lowest panel
# carries the label of the horizontal
# axis
# ===============================

function correlation_panel!(position, null, rows, families, limit, bins, last_panel)
    layout = GridLayout(position)
    edges  = range(-limit, limit; length = bins + 1)

    # Central 95 per cent of the null distribution
    band = (quantile(null, 0.025), quantile(null, 0.975))

    n_rows = length(families)

    axes_null = Axis(layout[1, 1], ylabel = "Pairs")
    axes_near = Axis(layout[2, 1];
                     xlabel = last_panel ? L"Pearson coefficient $r$" : "",
                     yticks = (-(1:n_rows), [label for (_, label) in families]))

    rowsize!(layout, 1, Fixed(HISTOGRAM_HEIGHT))
    rowsize!(layout, 2, Fixed(strip_height(families)))
    rowgap!(layout, 4)

    # Band and the reference at zero, beneath everything else
    for axes in (axes_null, axes_near)
        vspan!(axes, band[1], band[2], color = (NULL_COLOUR, 0.10))
        vlines!(axes, 0.0, color = (INK, 0.35), linestyle = :dash,
                linewidth = 0.8)
    end

    hist!(axes_null, null; bins = edges, color = (NULL_COLOUR, 0.85),
          strokewidth = 0.6, strokecolor = INK)

    for (k, values) in enumerate(rows)
        scatter!(axes_near, values, fill(-k, length(values));
                 color = NEIGHBOUR_COLOUR, markersize = 5)
    end

    # The horizontal axis of each panel belongs to its strip
    linkxaxes!(axes_null, axes_near)
    hidexdecorations!(axes_null, ticks = false, grid = false)
    hidespines!(axes_near, :l)
    axes_near.ytickcolor = :transparent

    xlims!(axes_near, -limit, limit)
    ylims!(axes_near, -(n_rows + 0.6), -0.4)

    return band
end

# ===============================
# Execution
# ===============================

function main()
    data = [generator_data(directory, families)
            for (_, directory, families, _) in GENERATORS]

    # Common symmetric limit, rounded up to the next multiple of 0.05
    extreme = maximum(maximum(abs, vcat(null, rows...)) for (null, rows) in data)
    limit   = ceil(extreme / 0.05) * 0.05

    @printf("Common limit: [%+.2f, %+.2f], %d bins\n", -limit, limit, N_BINS)

    # Two histograms, two strips, and room for the tick labels, the
    # label of the horizontal axis and the two panel labels
    height = 2 * HISTOGRAM_HEIGHT +
             sum(strip_height(families) for (_, _, families, _) in GENERATORS) + 100

    figure = Figure(size = (COLUMN_WIDTH, height))

    # Rows 1 and 3 hold the panels, rows 2 and 4 their labels
    for (k, (generator, _, families, label)) in enumerate(GENERATORS)
        null, rows = data[k]
        last_panel = k == length(GENERATORS)

        band = correlation_panel!(figure[2k - 1, 1], null, rows, families,
                                  limit, N_BINS, last_panel)
        panel_label!(figure[2k, 1], label)

        @printf("\nGenerator: %s %s\n", generator, label)
        @printf("  Unrelated pairs: %d\n", length(null))
        @printf("  Central 95%% band: [%+.6f, %+.6f]\n", band[1], band[2])
        for (i, (name, _)) in enumerate(families)
            inside = count(r -> band[1] <= r <= band[2], rows[i])
            @printf("  %-12s inside the band: %d of %d\n", name, inside, length(rows[i]))
        end
    end

    rowgap!(figure.layout, 2)
    rowgap!(figure.layout, 2, 8)

    save_figure(FIGURE_FILE, figure)
    println("\nFigure written to $(FIGURE_FILE)")

    return nothing
end

main()
