# ===============================
# Every constant of the study in one
# place. Scripts reach it through
# src/system.jl
# ===============================

# ===============================
# System parameters
# ===============================

const A  =  10.0
const B  =  14.87
const C  =   0.0
const M0 =  -1.27
const M1 =  -0.68

const MU = [A, B, C, M0, M1]

# ===============================
# Key
#
# The key is the triple (X0, EPSILON,
# ALPHA): the centre of the pair of
# initial conditions, the perturbation
# that separates them, and the order of
# derivation. The two trajectories start
# at X0 - EPSILON/2 and X0 + EPSILON/2
# (initial_conditions in system.jl)
# ===============================

const X0      = [0.1, 0.1, 0.1]
const EPSILON = [1.0e-15, 1.0e-15, 1.0e-15]
const ALPHA   = 0.98

# ===============================
# Integration
#
# Step size and number of retained
# memory terms. The binomial weights
# decay as j^(-1-ALPHA)
# ===============================

const H      = 0.001
const MEMORY = 10_000

# ===============================
# Transient discard
#
# The sequence starts where the moving
# average of the separation, taken over
# WINDOW time units, first reaches
# THRESHOLD times its saturation level
# ===============================

const WINDOW    = 5.0
const THRESHOLD = 0.95

# ===============================
# Quantization
#
#   k = floor(SCALE * d) mod 256
#
# The scale carries the significant
# part of d(t) down to the least
# significant digits of the mantissa,
# which are the ones most sensitive to
# the trajectory
# ===============================

const SCALE = 1.0e14

# ===============================
# Output directory and the file that
# carries the attractor extents
#
# R is not written here: it is computed
# once by 01_extents.jl and read from
# this file by every other script.
# Recomputing it from the trajectories
# that generate the sequence would make
# the generator non-causal
# ===============================

const RESULTS_DIR  = joinpath(@__DIR__, "..", "results")
const EXTENTS_FILE = joinpath(RESULTS_DIR, "extents.txt")

# ===============================
# Names of the figure files
#
# IEEE Access asks for each figure to
# be named with the first five letters
# of the author's surname followed by
# its position in the article:
#
#   pulid1.eps, pulid2.eps, ...
# ===============================

const FIGURE_PREFIX = "pulid"

const FIGURE_NUMBERS = Dict("chua_characteristic"  => 1,
                            "phase_portraits"      => 2,
                            "lyapunov_bifurcation" => 3,
                            "correlation"          => 4,
                            "breakdown"            => 5)

manuscript_figure(name, directory = RESULTS_DIR) =
    joinpath(directory, "$(FIGURE_PREFIX)$(FIGURE_NUMBERS[name]).eps")
