# ===============================
# Summary of the NIST report
#
# Five of the fifteen tests return more
# than one p-value per sequence, the
# non-overlapping template test alone
# returning one hundred and forty-eight,
# so the suite comprises 188 sub-tests.
#
# Each test is reported by how many of
# its sub-tests met both criteria,
# together with the least favourable
# proportion and the smallest P_T among
# them. The acceptance criterion is
# recomputed here rather than taken
# from the suite's asterisks, because
# the random excursion tests run on
# fewer sequences and so have a wider
# interval.
#
# The report of each generator, the
# pair of trajectories and the
# single-orbit readout, is summarized
# in turn, with the same criteria
# ===============================

include(joinpath(@__DIR__, "..", "src", "comparison.jl"))

# ===============================
# Input and output of each generator
# ===============================

const GENERATORS = (("pair", PAIR_DIR), ("single", SINGLE_DIR))

report_file(directory)  = joinpath(directory, "nist", "finalAnalysisReport.txt")
table_file(directory)   = joinpath(directory, "nist_table.tex")
summary_file(directory) = joinpath(directory, "nist_summary.txt")

# Significance level and the suite's uniformity threshold
const SIGMA                = 0.01
const UNIFORMITY_THRESHOLD = 0.0001

# ===============================
# The fifteen tests, in the order of
# the table, with the name the suite
# prints and the name the manuscript
# uses.
#
# The names on the left are those of
# this build of the suite. A different
# build may spell them differently,
# which is why a name that fails to
# match stops the table from being
# written rather than quietly removing
# a row
# ===============================

const TESTS = [
    ("Frequency",               "Frequency"),
    ("BlockFrequency",          "Frequency within a block"),
    ("CumulativeSums",          "Cumulative sums"),
    ("Runs",                    "Runs"),
    ("LongestRun",              "Longest run of ones"),
    ("Rank",                    "Binary matrix rank"),
    ("DFT",                     "Discrete Fourier transform"),
    ("NonOverlappingTemplate",  "Non-overlapping template"),
    ("OverlappingTemplate",     "Overlapping template"),
    ("Universal",               "Maurer's universal statistical"),
    ("ApproximateEntropy",      "Approximate entropy"),
    ("RandomExcursions",        "Random excursions"),
    ("RandomExcursionsVariant", "Random excursions variant"),
    ("Serial",                  "Serial"),
    ("LinearComplexity",        "Linear complexity"),
]

# ===============================
# Reading the report
#
# Each useful line carries ten bin
# counts, the uniformity p-value, the
# proportion as a/b and the name of the
# test. Asterisks mark what the suite
# considers a failure and are skipped
# ===============================

function read_report(file)
    isfile(file) || error("report not found: $(file). Run 08_nist.sh first.")

    records = Tuple{String,Float64,Int,Int}[]

    for line in eachline(file)
        fields = split(strip(line))
        length(fields) < 12 && continue

        # The proportion is the only field of the form a/b
        k = findfirst(field -> occursin(r"^\d+/\d+$", field), fields)
        k === nothing && continue

        passed, total = parse.(Int, split(fields[k], '/'))

        # The p-value is the numeric field before it, asterisks aside
        j = k - 1
        while j >= 1 && fields[j] == "*"
            j -= 1
        end
        value = tryparse(Float64, fields[j])
        value === nothing && continue

        push!(records, (fields[end], value, passed, total))
    end

    return records
end

# ===============================
# Acceptance criterion
#
# The proportion must fall within
# (1-sigma) +/- 3 sqrt(sigma(1-sigma)/n).
# The upper limit is not binding, since
# a proportion cannot exceed one
# ===============================

lower_limit(sigma, n) = (1 - sigma) - 3 * sqrt(sigma * (1 - sigma) / n)

# ===============================
# One family of sub-tests
# ===============================

function summarize(records, name)
    own = filter(record -> record[1] == name, records)
    isempty(own) && return nothing

    proportions = [record[3] / record[4] for record in own]
    values      = [record[2] for record in own]
    streams     = own[1][4]

    limit  = lower_limit(SIGMA, streams)
    passed = count(i -> proportions[i] >= limit && values[i] >= UNIFORMITY_THRESHOLD,
                   eachindex(own))

    return (passed     = passed,
            total      = length(own),
            proportion = minimum(proportions),
            uniformity = minimum(values),
            streams    = streams,
            limit      = limit)
end

# ===============================
# Summary of one generator's report
# ===============================

function nist_table(generator, directory)
    report  = report_file(directory)
    table   = table_file(directory)
    summary = summary_file(directory)

    # Outputs of an earlier run are removed first, so that a report that
    # cannot be summarized leaves nothing stale behind
    rm(table;   force = true)
    rm(summary; force = true)

    records = read_report(report)

    println("="^60)
    println("Generator: $(generator)")
    println("="^60)
    @printf("Lines read: %d\n\n", length(records))
    @printf("%-32s %-10s %-8s %-12s %-10s\n",
            "Test", "passed", "streams", "proportion", "P_T")

    rows          = String[]
    missing_tests = String[]
    stream_counts = Int[]
    subtests      = 0
    failures      = 0

    for (name, label) in TESTS
        result = summarize(records, name)

        if result === nothing
            @printf("%-32s %s\n", label, "ABSENT FROM THE REPORT")
            push!(missing_tests, "$(label) (looked for \"$(name)\")")
            continue
        end

        subtests += result.total
        failures += result.total - result.passed
        push!(stream_counts, result.streams)

        @printf("%-32s %-10s %-8d %-12.6f %-10.6f\n",
                label, "$(result.passed)/$(result.total)", result.streams,
                result.proportion, result.uniformity)

        push!(rows, @sprintf("        %-30s & \$%d/%d\$ & \$%.4f\$ & \$%.4f\$ \\\\",
                             label, result.passed, result.total,
                             result.proportion, result.uniformity))
    end

    @printf("\nSub-tests: %d, of which %d met both criteria\n",
            subtests, subtests - failures)

    # ===============================
    # One limit per stream count found
    # in the report. The random
    # excursion tests discard the
    # sequences whose random walk makes
    # too few cycles, so they run on
    # fewer than the rest and the
    # interval they are judged against
    # is wider
    # ===============================

    println("Lower limit on the proportion:")
    for streams in sort(unique(stream_counts); rev = true)
        tests = [label for (name, label) in TESTS
                 if (result = summarize(records, name)) !== nothing &&
                    result.streams == streams]
        @printf("  %.6f at %d streams  (%d test%s: %s)\n",
                lower_limit(SIGMA, streams), streams,
                length(tests), length(tests) == 1 ? "" : "s",
                join(tests, ", "))
    end

    # Under the null the p-values of the suite should themselves be uniform
    values = [record[2] for record in records]
    n      = length(values)
    println("\nDistribution of the uniformity p-values:")
    for threshold in (0.01, 0.05, 0.1, 0.25, 0.5, 0.75)
        @printf("  below %-6.2f: %4d   (%.1f expected)\n",
                threshold, count(<(threshold), values), threshold * n)
    end
    @printf("  mean %.4f over %d values  (0.5 expected)\n",
            sum(values) / n, n)

    # A table with a row missing is worse than no table at all
    # The counts that 13_criteria.jl judges. They are written even when
    # tests are absent, since the suite skips some tests on a sequence
    # that fails badly enough, and that is itself a result
    open(summary, "w") do file
        println(file, "# sub-tests  missing (either criterion)  tests absent")
        println(file, subtests, " ", failures, " ", length(missing_tests))
    end
    println("\nCounts written to $(summary)")

    if !isempty(missing_tests)
        println("\n", "="^60)
        println("TABLE NOT WRITTEN: the following tests were not found")
        for name in missing_tests
            println("  ", name)
        end
        println("The suite skips some tests when a sequence fails badly enough.")
        println("If the sequence passed the rest, check how this build of the")
        println("suite spells them in")
        println(report)
        println("="^60)
        return nothing
    end

    open(table, "w") do file
        for row in rows
            println(file, row)
        end
    end

    println("Table rows written to $(table)\n")

    return nothing
end

# ===============================
# Execution
# ===============================

function main()
    for (generator, directory) in GENERATORS
        nist_table(generator, directory)
    end

    return nothing
end

main()