# Every setting of the contagion experiment that the protocol (dev/plans/contagion-tests.md)
# leaves open. Changing one after the pilot needs a dated amendment there.

const PRIMARY_N = 50
const SIZES = (50, 100)
const FAMILIES = (:even, :heavy, :community, :smallworld)
const NTRAIN = 400                    # matched sets
const NTEST = 800
const NPILOT = 20                     # 5 per family
const SETSIZE = 5

# Seeds: size · 10⁶ + offset + k. Set k is of family mod1(k, 4). `planted` sets are for the
# planted effects only and never meet a simulated contagion.
const SEED_OFFSET = (train = 0, test = 100_000, pilot = 200_000, planted = 300_000)
set_seed(split::Symbol, n::Integer, k::Integer) = n * 1_000_000 + SEED_OFFSET[split] + k
family(k::Integer) = FAMILIES[mod1(k, length(FAMILIES))]

const DEGREE = (3.0, 6.0)             # expected mean degree, uniform
const RECIPROCITY = (0.0, 0.6)        # uniform
const NBLOCKS = 5                     # planted communities

# Contagion: recovery at rate 1, infection at rate STRENGTH / (spectral radius of the base).
const STRENGTH = 2.0
const STRENGTHS = (1.25, 2.0, 4.0)
const BURNIN = 25.0
const HORIZON = 50.0
const NRUNS = 5_000                   # 200 in the pilot; see the amendment after it

# λ = κ / (mean degree of the base network).
const KAPPAS = (1.0, 3.0, 10.0, 30.0, 100.0)
const NSAMPLES = 10_000               # where log Zλ is sampled

const ALPHAS = 10.0 .^ (-6:1:1)       # ridge penalties, per observation
const NFOLDS = 10
const NBOOT = 10_000
const NPERM = 100
const ANALYSIS_SEED = 20261229        # folds, bootstrap and permutations
const MIN_GAIN = 1.0                  # percent
const STRONG_GAIN = 2.0
const PERM_SHARE = 0.95
const PERM_MEDIAN = 0.1

const PLANTED = (0.0, 0.5, 1.0, 2.0, 5.0)   # percent
const NREPEATS = 400
