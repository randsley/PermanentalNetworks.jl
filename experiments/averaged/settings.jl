# Every setting of the study of averaged marginals (dev/plans/averaged-marginals.md). Those the protocol fixes say so.

const NEW_FAMILIES = (:networks, :heavytails, :tracking, :bands)
const CELLS = ((:networks, 10), (:networks, 20), (:heavytails, 10), (:heavytails, 20),
               (:tracking, 10), (:tracking, 20), (:bands, 20), (:bands, 100))
const DECIDING = Tuple((f, 20) for f in NEW_FAMILIES)             # protocol: decisions 1 and 2
const LARGE = (:bands, 100)                                       # decision 3
const N_MAIN = 1_000                                              # per cell (protocol)
const N_TRIAL = 20                                                # pilot

const CANDIDATES = (:average, :g90)
const COMPARED = (:sinkhorn, :halfway, :g75, :g90, :bethe, :corrected, :average)
const NEEDED = (:bethe, :corrected, :g90)                         # amendment 1: matrices where all of these converged
const NAMES = (sinkhorn = "Sinkhorn", halfway = "halfway", g75 = "γ = 0.75", g90 = "γ = 0.9", bethe = "Bethe",
               corrected = "corrected Sinkhorn", average = "average")

const LARGE_ERROR = 0.1                                           # protocol
const PRICE = 0.005
const MIN_LARGE = 50
const MAX_FAILURES = 0.02
const NEAR_ZERO = 0.002                                           # amendment 1, control
const BANDWIDTH = 4                                               # protocol: weights where |i - j| ≤ 4
const LAMBDA_RANGE = (0.1, 10.0)                                  # networks

# Stopping rule of the fractional method: no belief moves by more. The steps shrink by a factor γ or so.
const FRACTIONAL_TOL = 1e-8
const FRACTIONAL_MAXITER = 3_000

# Above every seed of the assignment study.
const NEW_SPLITS = (main = 0, pilot = 20_000, test = 40_000)
function averaged_seed(split::Symbol, family::Symbol, n::Integer, k::Integer)
    g = findfirst(==(family), NEW_FAMILIES)
    g === nothing && throw(ArgumentError("unknown family :$family"))
    1 <= k < 20_000 && 1 <= n < 1_000 || throw(ArgumentError("averaged_seed: n = $n or k = $k is out of range"))
    return 10_000_000_000 + g * 100_000_000 + n * 100_000 + NEW_SPLITS[split] + k
end
