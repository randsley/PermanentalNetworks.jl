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
# capped ensemble's pᵢᵢ at λ = 1000 (exact, small pools only).
function pool_rows(n, split, seed; caps, nrelabel, ceiling)
    pool = saidman_pool(n; seed)
    A, a = pool.compat, pool.attributes
    sec_local = @elapsed begin
        indeg, outdeg = vec(sum(A; dims = 1)), vec(sum(A; dims = 2))
        cyc = cycle_counts(A, 3)
    end
    maxlen(caps) > 3 && (cyc = cycle_counts(A, maxlen(caps)))
    ps = [idle_probability(A, κ; seed) for κ in KAPPAS]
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
