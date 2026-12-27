# Every setting of the exchange experiment that the protocol
# (dev/plans/exchange-experiment.md) leaves to be fixed before the pilot. Changing one
# after the pilot needs a dated amendment there.

const PRIMARY_N = 50
const SIZES = (25, 50, 100)
const NTRAIN = 200
const NTEST = 200
const NPILOT = 5

# Seeds: size · 10⁶ + offset + k. The three ranges cannot meet, for any size.
const SEED_OFFSET = (train = 0, test = 100_000, pilot = 200_000)
pool_seed(split::Symbol, n::Integer, k::Integer) = n * 1_000_000 + SEED_OFFSET[split] + k

const PRIMARY_CAP = 3
const CAPS = Dict(25 => (3,), 50 => (2, 3, 4), 100 => (3,))
const NRELABEL = Dict(25 => 1, 50 => 10, 100 => 1)     # the first is the primary outcome

# λ = κ / (mean out-degree of the pool), so that κ means the same at every pool size.
const KAPPAS = (0.3, 1.0, 3.0, 10.0, 30.0)

# Marginals: exact when the work allows, else sequential importance sampling.
const MAXWORK = 1e10
const SIS_NSAMPLES = 10_000
const SIS_NRUNS = 8

# logit(p) with p clipped to [CLIP, 1 - CLIP] first.
const CLIP = 1e-4

const ALPHAS = 10.0 .^ (-6:1:0)       # ridge penalties, per observation
const NFOLDS = 10
const NBOOT = 10_000
const NPERM = 100
const ANALYSIS_SEED = 20261227        # folds, bootstrap and permutations
const MIN_GAIN = 1.0                  # percent

# The shuffled control is flagged when shuffling helps systematically: more than 95 % of
# the permutations gain, or their median gain exceeds a tenth of MIN_GAIN.
const PERM_SHARE = 0.95
const PERM_MEDIAN = MIN_GAIN / 10
