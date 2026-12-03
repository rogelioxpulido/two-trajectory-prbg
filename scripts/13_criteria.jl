# ===============================
# Criteria of the comparison
#
# Reads what scripts 06 and 09-12
# wrote and applies the criteria fixed
# for the comparison. It computes
# nothing new.
#
# Every threshold is set so that a
# perfect generator fails it by chance
# with probability of about one per
# cent. For the neighbouring keys that
# holds over all eleven families
# together, not per family: with eleven
# tests, a per-family limit of one per
# cent would fail a perfect generator
# somewhere about twelve per cent of
# the time.
#
#   neighbouring keys  at most 8 of 50 outside the 95% band
#                      at most 8 of 50 with |z| > 2
#   NIST SP 800-22     at most 4 of 188 sub-tests missing
#   TestU01            at most 2 of 140 suspect p-values
#   ENT                reported, not judged
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))
include(joinpath(@__DIR__, "..", "src", "testu01.jl"))

using Statistics: quantile, std

# ===============================
# Thresholds
# ===============================

const MAX_OUTSIDE_BAND = 8
const MAX_Z_ABOVE_2    = 8
const MAX_NIST_MISSING = 4
const MAX_SUSPECT      = 2

const SUMMARY_FILE = joinpath(COMPARISON_DIR, "criteria.txt")

# ===============================
# Families and generators
# ===============================

const SHARED_FAMILIES  = ["x0_e1", "x0_e2", "x0_e3", "alpha"]
const EPSILON_FAMILIES = ["epsilon_e1", "epsilon_e2", "epsilon_e3"]

const GENERATORS = (("pair",   PAIR_DIR,   vcat(SHARED_FAMILIES, EPSILON_FAMILIES)),
                    ("single", SINGLE_DIR, SHARED_FAMILIES))

# ===============================
# Reading
# ===============================

function required(file, script)
    isfile(file) || error("not found: $(file). Run $(script) first.")
    return file
end

function read_column(file, column)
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
# Neighbouring keys of one family
#
# The band is the central 95 per cent
# of the generator's own null, as in
# 07_correlation_figure.jl
# ===============================

function family_counts(directory, family, band)
    file = required(joinpath(directory, "neighbours_$(family).txt"),
                    "06_neighbouring_keys.jl")

    r = read_column(file, 4)
    z = read_column(file, 7)

    outside = count(value -> !(band[1] <= value <= band[2]), r)
    above   = count(value -> abs(value) > 2, z)

    passed = outside <= MAX_OUTSIDE_BAND && above <= MAX_Z_ABOVE_2

    return (outside = outside, above = above, keys = length(r), passed = passed)
end

# ===============================
# NIST: the counts written by
# 09_nist_table.jl
#
# The suite skips some tests when a
# sequence fails badly enough, so a
# report with tests absent fails
# ===============================

function nist_counts(directory)
    file    = required(joinpath(directory, "nist_summary.txt"), "09_nist_table.jl")
    total   = Int(read_column(file, 1)[1])
    missing = Int(read_column(file, 2)[1])
    absent  = Int(read_column(file, 3)[1])

    passed = absent == 0 && missing <= MAX_NIST_MISSING

    return (total = total, missing = missing, absent = absent, passed = passed)
end

# ===============================
# TestU01: the parser lives in
# src/testu01.jl, shared with
# 16_scale_breakdown.jl
# ===============================

function testu01_counts(directory)
    rabbit = testu01_summaries(required(joinpath(directory, "testu01_rabbit.txt"),
                                        "11_testu01.sh"))
    block  = testu01_summaries(required(joinpath(directory, "testu01_block.txt"),
                                        "11_testu01.sh"); deduplicate = true)

    rabbit.summaries == 1 || error("expected one summary in the Rabbit output, found $(rabbit.summaries)")
    block.summaries  == 6 || error("expected six summaries in the BlockAlphabit output, found $(block.summaries)")

    statistics = rabbit.statistics + block.statistics
    suspect    = rabbit.suspect + block.suspect

    return (statistics = statistics, suspect = suspect, passed = suspect <= MAX_SUSPECT)
end

# ===============================
# ENT, reported only
#
# The chi-square percentage is kept as
# printed, since ENT writes "less than
# 0.01" or "more than 99.99" at the
# extremes
# ===============================

function ent_values(file)
    text = read(file, String)

    entropy = parse(Float64, match(r"Entropy = ([0-9.]+)", text)[1])
    chi_pct = strip(match(r"would exceed this value\s+((?:less than |more than )?[0-9.]+) percent",
                          text)[1])
    serial  = parse(Float64, match(r"Serial correlation coefficient is (-?[0-9.]+)", text)[1])

    return (entropy = entropy, chi_pct = chi_pct, serial = serial)
end

# ===============================
# Cost, reported only
# ===============================

function cost_ratio()
    file    = required(joinpath(COMPARISON_DIR, "cost.txt"), "12_cost.jl")
    names   = String[]
    seconds = Float64[]
    for line in eachline(file)
        trimmed = strip(line)
        isempty(trimmed)         && continue
        startswith(trimmed, "#") && continue
        fields = split(trimmed)
        push!(names, fields[1])
        push!(seconds, parse(Float64, fields[3]))
    end
    return seconds[findfirst(==("pair"), names)] / seconds[findfirst(==("single"), names)]
end

# ===============================
# Execution
# ===============================

mark(passed) = passed ? "pass" : "FAIL"

function main()
    lines = String[]
    say(text) = (println(text); push!(lines, text))

    results = Dict{String,Any}()

    for (generator, directory, families) in GENERATORS
        null      = read_column(required(joinpath(directory, "null.txt"),
                                         "06_neighbouring_keys.jl"), 1)
        band      = (quantile(null, 0.025), quantile(null, 0.975))
        effective = 1.0 / std(null)^2

        say("="^64)
        say("Generator: $(generator)")
        say("="^64)
        say(@sprintf("Null: %d pairs, 95%% band [%+.4f, %+.4f], effective samples %.0f",
                     length(null), band[1], band[2], effective))

        say("\nNeighbouring keys (at most $(MAX_OUTSIDE_BAND) outside the band, " *
            "at most $(MAX_Z_ABOVE_2) with |z| > 2)")
        counts = Dict{String,Any}()
        for family in families
            c = family_counts(directory, family, band)
            counts[family] = c
            say(@sprintf("  %-12s outside %2d of %d   |z| > 2: %2d   %s",
                         family, c.outside, c.keys, c.above, mark(c.passed)))
        end

        nist = nist_counts(directory)
        say(@sprintf("\nNIST SP 800-22: %d of %d sub-tests missing (at most %d), %d tests absent   %s",
                     nist.missing, nist.total, MAX_NIST_MISSING, nist.absent,
                     mark(nist.passed)))

        tu = testu01_counts(directory)
        say(@sprintf("TestU01: %d of %d statistics suspect (at most %d)   %s",
                     tu.suspect, tu.statistics, MAX_SUSPECT, mark(tu.passed)))

        bytes = ent_values(required(joinpath(directory, "ent_bytes.txt"), "10_ent.sh"))
        bits  = ent_values(required(joinpath(directory, "ent_bits.txt"),  "10_ent.sh"))
        say(@sprintf("ENT, bytes: entropy %.6f, chi-square exceeded %s%%, serial correlation %+.6f",
                     bytes.entropy, bytes.chi_pct, bytes.serial))
        say(@sprintf("ENT, bits:  entropy %.6f, chi-square exceeded %s%%, serial correlation %+.6f",
                     bits.entropy, bits.chi_pct, bits.serial))

        results[generator] = (counts = counts, nist = nist, testu01 = tu,
                              effective = effective)
    end

    # ---------------------------
    # Summary
    # ---------------------------

    passes_all(r) = all(c.passed for c in values(r.counts)) &&
                    r.nist.passed && r.testu01.passed

    pair   = results["pair"]
    single = results["single"]

    say("\n" * "="^64)
    say("Summary")
    say("="^64)
    say("Pair passes every criterion:          $(passes_all(pair) ? "yes" : "no")")
    say("Single orbit passes every criterion:  $(passes_all(single) ? "yes" : "no")")
    say(@sprintf("Effective samples, pair / single:     %.0f / %.0f",
                 pair.effective, single.effective))
    say(@sprintf("Cost per bit, pair / single:          %.3f", cost_ratio()))

    open(SUMMARY_FILE, "w") do io
        foreach(line -> println(io, line), lines)
    end
    println("\nWritten to $(SUMMARY_FILE)")

    return nothing
end

main()
