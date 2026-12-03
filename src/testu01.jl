# ===============================
# Reading the output of the TestU01
# batteries
#
# Shared by 13_criteria.jl and
# 16_scale_breakdown.jl, so that both
# count suspect statistics in the same
# way.
#
# Each battery prints one summary per
# run: Rabbit one, BlockAlphabit six,
# one per word size. A summary either
# says that all tests were passed or
# lists the suspect tests between two
# dashed lines. Alphabit is not counted,
# since BlockAlphabit contains it.
#
# Two statistics of BlockAlphabit are
# counted once rather than twice. For
# w = 16 the bits of each 32-bit word
# are only regrouped in two halves, so
# every walk of L = 64 or L = 320 bits
# contains the same bits as for w = 32,
# and the statistic H of RandomWalk1,
# which counts the ones in each walk,
# is the same number. The two copies
# are compared, and the script stops if
# they ever differ, so this can never
# hide a result
# ===============================

const DUPLICATE_WORD = "16"
const DUPLICATE_OF   = "32"
const DUPLICATE_L    = ("64", "320")

is_duplicate(w, line) =
    w == DUPLICATE_WORD &&
    any(L -> occursin("RandomWalk1 H (L = $(L))", line), DUPLICATE_L)

function testu01_summaries(file; deduplicate = false)
    statistics = 0
    suspect    = 0
    summaries  = 0

    inside_summary = false
    inside_list    = false

    # Word size of the current run, and the H values of RandomWalk1 by
    # word size and walk length, as TestU01 prints them
    w      = ""
    walk_L = ""
    wanted = false
    h      = Dict{Tuple{String,String},String}()

    for line in eachline(file)
        m = match(r"CreateBitBlockGen:.*w\s*=\s*(\d+)", line)
        if m !== nothing
            w = m[1]
            continue
        end

        m = match(r"L0\s*=\s*(\d+)", line)
        if m !== nothing
            walk_L = m[1]
            continue
        end

        if occursin("Statistic H", line)
            wanted = true
            continue
        end

        if wanted && occursin("p-value of test", line)
            h[(w, walk_L)] = split(strip(split(line, ':')[2]))[1]
            wanted = false
            continue
        end

        if occursin("Summary results of", line)
            summaries     += 1
            inside_summary = true
            inside_list    = false
            continue
        end

        inside_summary || continue

        if occursin("Number of statistics:", line)
            statistics += parse(Int, split(line, ':')[2])
            if deduplicate && w == DUPLICATE_WORD
                statistics -= length(DUPLICATE_L)
            end
        elseif occursin(r"^\s*-{10,}\s*$", line)
            # The list of suspect tests lies between two dashed lines. The
            # second one closes the summary: when nearly every test fails,
            # no "All other tests were passed" line follows it
            if inside_list
                inside_summary = false
            end
            inside_list = !inside_list
        elseif inside_list && occursin(r"^\s*\d+\s+\S", line)
            if !(deduplicate && is_duplicate(w, line))
                suspect += 1
            end
        elseif occursin("All tests were passed", line) ||
               occursin("All other tests were passed", line)
            inside_summary = false
            inside_list    = false
        end
    end

    if deduplicate
        for L in DUPLICATE_L
            copy     = get(h, (DUPLICATE_WORD, L), nothing)
            original = get(h, (DUPLICATE_OF, L), nothing)
            (copy === nothing || original === nothing) &&
                error("RandomWalk1 H with L = $(L) not found for w = $(DUPLICATE_WORD) " *
                      "and w = $(DUPLICATE_OF) in $(file)")
            copy == original ||
                error("RandomWalk1 H with L = $(L) differs between w = $(DUPLICATE_WORD) " *
                      "($(copy)) and w = $(DUPLICATE_OF) ($(original)) in $(file). " *
                      "It cannot be counted once.")
        end
    end

    return (statistics = statistics, suspect = suspect, summaries = summaries)
end
