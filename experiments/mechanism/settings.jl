# Every setting of the mechanism experiment (dev/plans/contagion-mechanism.md). Networks, null
# draws, simulation times, runs, penalties and bootstrap are those of the first experiment.

include("../contagion/settings.jl")

const M_TRAIN = 1_200                        # matched sets of 50 vertices
const M_TEST = 800
const M_TRAIN_LARGE = 400                    # and of 100
const M_TEST_LARGE = 800
const M_PILOT = 20
# Offsets above those of the first experiment, which stop below 301,000.
const M_OFFSET = (train = 400_000, test = 500_000, pilot = 600_000)
mech_seed(split::Symbol, n::Integer, k::Integer) = n * 1_000_000 + M_OFFSET[split] + k

const S_RANGE = (1.5, 4.0)                   # infection strength, uniform, one value per set
const KAPPA = 3.0
const MARGINAL_SAMPLES = 2_000               # per run, 8 runs, for occupancy and entropy
const MARGINAL_WORK = 1e6                    # exact marginals up to this much work

const EQUIVALENCE = 2.0                      # percent
const M_PLANTED = (; q1 = (0.0, 0.5, 1.0, 2.0, 5.0), q2 = (0.0, 0.5, 0.7, 1.0, 2.0, 5.0))
const M_DECISIVE = ((1, 2.0), (2, 0.7), (2, 2.0))   # the protocol's requirements: more repeats
