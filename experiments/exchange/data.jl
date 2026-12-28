# Tables: one row per pair, written and read as plain CSV (no field contains a comma).

using Printf

maxlen(caps) = max(3, maximum(caps))

pair_header(caps, nrelabel) = join([
    "split,pool,pair,patient_blood,donor_blood,pra,female,spouse,indeg,outdeg";
    ["cyc_$l" for l in 2:maxlen(caps)]; ["p_$k" for k in eachindex(KAPPAS)];
    ["unmatched_$(c)_$r" for c in caps for r in 1:nrelabel]; "ceiling_$PRIMARY_CAP"], ",")

const POOL_HEADER = join([
    "split,pool,n,eligible,sec_local,sec_clearing,sec_ceiling";
    ["$(f)_$k" for k in eachindex(KAPPAS)
     for f in ("lambda", "method", "status", "sec", "maxstderr", "ess")]], ",")

# The rows of one pool, and its line of timings and sampling errors. `ceiling` adds the
# capped ensemble's pᵢᵢ at λ = 1000 (exact, small pools only). pᵢᵢ is computed for the κ
# with index in `ks`; the columns of the others hold NaN.
function pool_rows(n, split, seed; caps, nrelabel, ceiling, ks = eachindex(KAPPAS))
    pool = saidman_pool(n; seed)
    A, a = pool.compat, pool.attributes
    sec_local = @elapsed begin
        indeg, outdeg = vec(sum(A; dims = 1)), vec(sum(A; dims = 2))
        cyc = cycle_counts(A, 3)
    end
    maxlen(caps) > 3 && (cyc = cycle_counts(A, maxlen(caps)))
    skipped = (; p = fill(NaN, n), λ = NaN, seconds = NaN, method = :skipped, status = :skipped,
               maxstderr = NaN, ess = NaN)
    ps = [k in ks ? idle_probability(A, KAPPAS[k]; seed) : skipped for k in eachindex(KAPPAS)]
    sec_clearing = @elapsed out = [unmatched_relabelled(A, c; seed = relabel_seed(seed, r))
                                   for c in caps for r in 1:nrelabel]
    sec_ceiling = @elapsed top = ceiling ?
        capped_ensemble(A; λ = 1000, maxcycle = PRIMARY_CAP).unmatched : fill(NaN, n)
    f(x) = @sprintf("%.10g", x)
    rows = [join([split; seed; i; a.patient_blood[i]; a.donor_blood[i]; a.pra[i]; Int(a.female[i]);
                  Int(a.spouse[i]); indeg[i]; outdeg[i]; cyc[i, 2:end]; [f(p.p[i]) for p in ps];
                  [Int(u[i]) for u in out]; f(top[i])], ",") for i in 1:n]
    eligible = count(>(0), sum(cyc[:, 2:PRIMARY_CAP]; dims = 2))
    info = join([split; seed; n; eligible; f(sec_local); f(sec_clearing); f(sec_ceiling);
                 reduce(vcat, [[f(p.λ), p.method, p.status, f(p.seconds), f(p.maxstderr), f(p.ess)]
                               for p in ps])], ",")
    return rows, info
end

# Column name => strings.
function read_table(file)
    lines = readlines(file)
    head = split(lines[1], ",")
    cells = [split(l, ",") for l in lines[2:end]]
    all(c -> length(c) == length(head), cells) || error("$file: rows of different lengths")
    return Dict(String(h) => [String(c[j]) for c in cells] for (j, h) in enumerate(head))
end
num(t, name) = parse.(Float64, t[name])

# Compute the pools with these seeds, appending to <stem>-n<n>-pairs.csv and -pools.csv
# after each one. Pools already in both files are skipped, so an interrupted run can go on
# where it stopped: a pool counts as done once its line is in the pools file, which is
# written last, and rows of a pool that is not done are dropped first.
function append_pools(stem, n, split, seeds; caps, nrelabel, ceiling, ks)
    fpairs, fpools = "$stem-n$n-pairs.csv", "$stem-n$n-pools.csv"
    if !isfile(fpools)
        write(fpairs, pair_header(caps, nrelabel) * "\n")
        write(fpools, POOL_HEADER * "\n")
    end
    ncells = count(==(','), POOL_HEADER)
    lines = filter(l -> count(==(','), l) == ncells, readlines(fpools))      # drop a cut line
    done = Set(String(Base.split(l, ",")[2]) for l in lines[2:end])
    rows = readlines(fpairs)
    kept = [rows[1]; filter(l -> occursin(',', l) && String(Base.split(l, ",")[2]) in done, rows[2:end])]
    write(fpools, join(lines, "\n") * "\n")
    write(fpairs, join(kept, "\n") * "\n")
    for (j, seed) in enumerate(seeds)
        string(seed) in done && continue
        t = @elapsed (r, info) = pool_rows(n, split, seed; caps, nrelabel, ceiling, ks)
        open(io -> println(io, join(r, "\n")), fpairs, "a")
        open(io -> println(io, info), fpools, "a")
        println("n = $n, $split $j of $(length(seeds)): ", round(t; digits = 1), " s")
        flush(stdout)
    end
end

# Recompute the first, middle and last saved pools of <stem>-pools.csv. Their seeds if
# every row of pairs comes out identical, else none (nor if nothing is saved).
function reproduces(stem, n, split; kw...)
    isfile("$stem-pools.csv") || return Int[]
    seeds = parse.(Int, read_table("$stem-pools.csv")["pool"])
    isempty(seeds) && return seeds
    saved = readlines("$stem-pairs.csv")
    chosen = unique(seeds[[1, (1 + end) ÷ 2, end]])
    same = all(chosen) do seed
        rows, _ = pool_rows(n, split, seed; kw...)
        rows == filter(l -> startswith(l, "$split,$seed,"), saved)
    end
    return same ? chosen : Int[]
end
