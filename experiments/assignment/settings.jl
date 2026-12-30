# Every setting of the assignment study (dev/plans/assignment-marginals.md). Those the protocol fixes say so.

const FAMILIES = (:gaussian, :points, :clusters, :sparse, :fourcycles)
const TUNING_FAMILIES = (:gaussian, :points)                        # protocol
const UNSEEN_FAMILIES = (:clusters, :sparse, :fourcycles)
const TUNING_SIZES = (8, 12)
const TEST_SIZES = (8, 12, 16)
const N_TUNING = 400                         # per family and size (protocol)
const N_TEST = 300
const N_PILOT = 20

# Matrix k of a split has its own random stream.
const SPLIT_OFFSET = (tuning = 0, test = 10_000, pilot = 20_000, blocks = 30_000, bose = 40_000, bosepilot = 60_000)
study_seed(split::Symbol, group::Integer, n::Integer, k::Integer) =
    group * 100_000_000 + n * 100_000 + SPLIT_OFFSET[split] + k

# W = exp(L / temperature). 1/temperature stays in this range; log weights have unit spread first.
const BETA_RANGE = (0.05, 20.0)

const ERROR_MARK = 0.05                      # protocol: a matrix is "wrong" above this T
const CATCH_TUNING = 0.95                    # protocol
const CATCH_TEST = 0.90
const FLAG_LIMIT = 0.30
const GAIN_MARK = 10.0                       # percent
const MIN_SIDE = 50                          # matrices on each side of ERROR_MARK
const MAX_FAILED = 0.02

const LOG_FLOOR = 1e-12                      # estimates in log errors (protocol)
const T_FLOOR = 1e-6                         # T and distances, before logs: below it lies solver error
const PENALTIES = 10.0 .^ (-6:0.5:2)         # ridge
const FOLDS = 10
const NBOOT = 10_000

const BOSE_SIZES = (40, 80, 150)             # amendment 1
const BOSE_T = (0.6, 1.0, 1.4)
const N_BOSE = 2_000
const N_BOSE_SMALL = 500                     # at N = 12, with exact marginals
const BLOCK_SIZES = (12, 24, 50, 100, 200)
const N_BLOCKS = 20
