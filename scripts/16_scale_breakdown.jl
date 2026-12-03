# ===============================
# Breakdown scale of each generator
#
# Reads the TestU01 outputs written by
# 15_scale_testu01.sh and applies the
# criteria fixed before the runs:
#
#   pass at a scale   suspect statistics
#                     at most L, with L
#                     set so that a
#                     perfect stream fails
#                     somewhere among the
#                     nine scales with
#                     probability of about
#                     one per cent
#   breakdown scale   the coarsest scale
#                     at which the
#                     generator passes and
#                     keeps passing at
#                     every finer scale
#   sanity            both generators pass
#                     at 10^14, or nothing
#                     is interpreted
#
# The suspect statistics are counted
# with the parser of src/testu01.jl,
# the same as 13_criteria.jl
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))
include(joinpath(@__DIR__, "..", "src", "testu01.jl"))
include(joinpath(@__DIR__, "..", "src", "style.jl"))

# ===============================
# Scales, as in 14_scale_streams.jl
# ===============================

const EXPONENTS  = 14:-1:6
const SCALE_DIR  = joinpath(RESULTS_DIR, "scale")
const GENERATORS = ("pair", "single")

const BREAKDOWN_FILE = joinpath(SCALE_DIR, "breakdown.txt")
const FIGURE_FILE    = manuscript_figure("breakdown", SCALE_DIR)

# Chance that a statistic of a perfect stream falls outside
# [0.001, 0.999], and the family-wise level over the nine scales
const P_SUSPECT  = 0.002
const FAMILYWISE = 0.01

# One colour per generator, as elsewhere
const COLOURS = Dict("pair" => PALETTE[1], "single" => PALETTE[2])
const LABELS  = Dict("pair" => L"d(t)", "single" => L"s(t)")

# ===============================
# Pass limit for n statistics
#
# The smallest L such that a perfect
# stream exceeds it at some scale with
# probability at most FAMILYWISE
# ===============================

function tail(n, p, k)
    k > n && return big(0.0)
    return sum(binomial(big(n), j) * big(p)^j * (1 - big(p))^(n - j) for j in k:n)
end

function pass_limit(n, scales)
    for limit in 0:n
        per_scale = Float64(tail(n, P_SUSPECT, limit + 1))
        if 1 - (1 - per_scale)^scales <= FAMILYWISE
            return limit
        end
    end
    return n
end

# ===============================
# Suspect statistics of one stream
# ===============================

function counts(generator, exponent)
    file(battery) = joinpath(SCALE_DIR, generator, "testu01_$(battery)_1e$(exponent).txt")

    for battery in ("rabbit", "block")
        isfile(file(battery)) ||
            error("not found: $(file(battery)). Run 15_scale_testu01.sh first.")
    end

    rabbit = testu01_summaries(file("rabbit"))
    block  = testu01_summaries(file("block"); deduplicate = true)

    rabbit.summaries == 1 ||
        error("expected one summary in $(file("rabbit")), found $(rabbit.summaries)")
    block.summaries == 6 ||
        error("expected six summaries in $(file("block")), found $(block.summaries)")

    return (statistics = rabbit.statistics + block.statistics,
            suspect    = rabbit.suspect + block.suspect)
end

# ===============================
# Breakdown scale: the last scale of
# the run of passes that starts at
# 10^14, or nothing if 10^14 fails
# ===============================

function breakdown(passed)
    first(passed) || return nothing
    k = findfirst(!, passed)
    return k === nothing ? last(EXPONENTS) : EXPONENTS[k - 1]
end

# ===============================
# The figure
# ===============================

function breakdown_figure(results, limits)
    figure = Figure(size = (COLUMN_WIDTH, 0.80 * COLUMN_WIDTH))

    axes = Axis(figure[1, 1];
                xlabel   = L"Quantization scale $\log_{10} S$",
                ylabel   = "Suspect statistics",
                xreversed = true,
                xticks   = collect(EXPONENTS),
                yscale   = Makie.pseudolog10,
                yticks   = [0, 1, 2, 5, 10, 20, 50, 100])

    # Pass limit, beneath the data. It is the same for every scale when
    # TestU01 reports the same number of statistics everywhere
    if allequal(limits)
        hlines!(axes, first(limits); color = INK, linestyle = :dash, linewidth = 0.8)
    else
        lines!(axes, collect(EXPONENTS), limits; color = INK, linestyle = :dash,
               linewidth = 0.8)
    end

    for generator in GENERATORS
        scatterlines!(axes, collect(EXPONENTS), results[generator];
                      color = COLOURS[generator], markercolor = COLOURS[generator],
                      linewidth = LINEWIDTH, markersize = 7,
                      label = LABELS[generator])
    end

    Legend(figure[0, 1], axes;
           orientation = :horizontal,
           framevisible = false)

    rowgap!(figure.layout, 4)

    return figure
end

# ===============================
# Execution
# ===============================

function main()
    lines = String[]
    say(text) = (println(text); push!(lines, text))

    suspect = Dict{String,Vector{Int}}()
    passed  = Dict{String,Vector{Bool}}()
    limits  = Int[]

    for generator in GENERATORS
        say("Generator: $(generator)")

        suspect[generator] = Int[]
        passed[generator]  = Bool[]

        for (i, exponent) in enumerate(EXPONENTS)
            c     = counts(generator, exponent)
            limit = pass_limit(c.statistics, length(EXPONENTS))

            # Both generators are tested with the same batteries on streams
            # of the same length, so the limit is shared between them
            if length(limits) < i
                push!(limits, limit)
            elseif limits[i] != limit
                error("the number of statistics differs between the generators at 10^$(exponent)")
            end

            ok = c.suspect <= limit
            push!(suspect[generator], c.suspect)
            push!(passed[generator], ok)

            say(@sprintf("  10^%-3d %3d of %d statistics suspect (at most %d)   %s",
                         exponent, c.suspect, c.statistics, limit,
                         ok ? "pass" : "FAIL"))
        end
        say("")
    end

    # ---------------------------
    # Breakdown scales
    # ---------------------------

    scales = Dict(generator => breakdown(passed[generator]) for generator in GENERATORS)

    say("="^64)
    say("Breakdown scales")
    say("="^64)

    if any(isnothing, values(scales))
        failed = join([g for g in GENERATORS if scales[g] === nothing], " and ")
        say("Sanity check failed: $(failed) did not pass at 10^14.")
        say("Nothing is interpreted until this is understood.")
    else
        for generator in GENERATORS
            say(@sprintf("  %-7s passes down to 10^%d", generator, scales[generator]))
        end

        # Positive when the pair passes down to a coarser scale
        difference = scales["single"] - scales["pair"]
        say(@sprintf("\nDifference between the breakdown scales: %d decade%s",
                     abs(difference), abs(difference) == 1 ? "" : "s"))
    end

    open(BREAKDOWN_FILE, "w") do io
        foreach(line -> println(io, line), lines)
    end
    println("\nWritten to $(BREAKDOWN_FILE)")

    save_figure(FIGURE_FILE, breakdown_figure(suspect, limits))
    println("Figure written to $(FIGURE_FILE)")

    return nothing
end

main()
