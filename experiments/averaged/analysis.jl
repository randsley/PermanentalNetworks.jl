# The decisions of the protocol, with amendment 1.

using Random, Statistics

cell(rows, c) = filter(r -> (r.family, r.n) == c, rows)
usable(rows) = filter(r -> all(y -> r[Symbol("ok_", y)], NEEDED), rows)
failed_share(rows, y) = count(r -> !r[Symbol("ok_", y)], rows) / length(rows)

"Cells where the candidate, or Bethe, failed on more than 2 % of the matrices."
too_many(rows, y, cells) = [c for c in cells if max(failed_share(cell(rows, c), y), failed_share(cell(rows, c), :bethe)) > MAX_FAILURES]

"""
T of each method on the matrices of each cell where all needed methods converged: `cell => (; bethe, average, …)`.
"""
function error_table(rows, cells = CELLS)
    map(cells) do c
        r = usable(cell(rows, c))
        isempty(r) && error("no usable matrix in cell $c")
        c => (; (y => Float64[x[Symbol("T_", y)] for x in r] for y in COMPARED)...)
    end
end

# Bootstrap of the mean over cells of the mean of x within each: matrices are redrawn within cells.
function boot_means(xs; nboot = NBOOT, seed = 1)
    rng = Xoshiro(seed)
    return [mean(sum(@inbounds(x[rand(rng, 1:length(x))]) for _ in eachindex(x)) / length(x) for x in xs) for _ in 1:nboot]
end
interval(xs; kw...) = (b = boot_means(xs; kw...); (; estimate = mean(mean.(xs)), lo = quantile(b, 0.025), hi = quantile(b, 0.975)))
upper(x; kw...) = quantile(boot_means([x]; kw...), 0.95)

"Decision 1 on the tables of the deciding cells: large errors at most half as frequent as Bethe's."
function safer(tables, y; failed = (), kw...)
    large(t, z) = Float64.(t[z] .> LARGE_ERROR)
    bethe, share = mean(mean(large(t, :bethe)) for t in tables), mean(mean(large(t, y)) for t in tables)
    count_ = round(Int, sum(sum(large(t, :bethe)) for t in tables))
    d = interval([large(t, y) .- large(t, :bethe) for t in tables]; kw...)
    verdict = !isempty(failed) ? :failures : count_ < MIN_LARGE ? :not_testable :
              share <= bethe / 2 && d.hi < 0 ? :pass : :fail
    return (; bethe, share, count = count_, d.estimate, d.lo, d.hi, verdict)
end

"Decision 2: nowhere a mean error more than 0.005 above Bethe's."
function no_price(tables, y; failed = (), kw...)
    diffs = [t[y] .- t.bethe for t in tables]
    bounds = [upper(d; kw...) for d in diffs]
    return (; means = mean.(diffs), bounds, verdict = !isempty(failed) ? :failures : all(<=(PRICE), bounds) ? :pass : :fail)
end

"Decision 3: the same on the large bands, and no more large errors than Bethe."
function still_so(table, y; failed = (), kw...)
    p = no_price([table], y; failed, kw...)
    share, bethe = mean(table[y] .> LARGE_ERROR), mean(table.bethe .> LARGE_ERROR)
    return (; mean = only(p.means), bound = only(p.bounds), share, bethe,
            verdict = p.verdict === :pass && share > bethe ? :fail : p.verdict)
end

"Amendment 1: mean T of the average less that of the fractional method."
rivals(tables; kw...) = (d = interval([t.average .- t.g90 for t in tables]; kw...); (; d..., wins = d.hi < 0))

"What the protocol does with the verdicts `(d1, d2, d3)` of each candidate."
function outcome_of(average, g90, wins::Bool)
    all3(v) = all(==(:pass), v)
    all3(average) && wins && return "propose the average as the default"
    all3(g90) && return "propose γ = 0.9 as the default"
    single(v) = all3(v) ? "offer as an option" : v[1] !== :pass ? "no change" :
                v[2] === :pass ? "offer as an option, for n up to about 20" : "offer as an option for avoiding large errors, with its price stated"
    return "no new default; average: $(single(average)); γ = 0.9: $(single(g90))"
end

"Control: Bethe's and the candidate's errors swapped at random within matrices."
function swapped(tables, y, rng)
    map(tables) do t
        s = rand(rng, Bool, length(t.bethe))
        merge(t, NamedTuple{(:bethe, y)}((ifelse.(s, t[y], t.bethe), ifelse.(s, t.bethe, t[y]))))
    end
end
