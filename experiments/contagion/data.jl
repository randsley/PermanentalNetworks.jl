# The main run: one row per network, in files that grow by whole matched sets.

using Dates, MatrixPermanents

# Contagion settings: name => (strength, share infected at the start).
const CONTAGION = ("s2" => (2.0, 1.0), "s125" => (1.25, 1.0), "s4" => (4.0, 1.0), "start10" => (2.0, 0.1))
const TIMES = ("sec_measures", "sec_sis", "sec_z")          # the only columns that vary between runs

header() = join(["split"; "set"; "family"; "network"; "n"; "degree"; "base_radius"; string.(MEASURES)...;
                 ["$(f)_$name" for (name, _) in CONTAGION for f in ("prevalence", "stderr", "extinct", "surviving")];
                 ["$(f)_$k" for k in eachindex(KAPPAS) for f in ("z", "zse", "method", "status")]; TIMES...], ",")

# The rows of set k. `networks` are numbers of null draws, 0 standing for the base network;
# `contagion` names the settings simulated and `ks` the κ computed (others hold NaN).
function set_rows(n, split, k; networks = 1:SETSIZE, contagion = first.(CONTAGION), ks = eachindex(KAPPAS),
                  nruns = NRUNS)
    seed = set_seed(split, n, k)
    s = matched_set(n, k, seed)
    nets = [j == 0 ? s.base : s.draws[j] for j in networks]
    sec_b = @elapsed B = measures.(nets)
    jobs = [(i, name) for i in eachindex(nets) for name in contagion]
    out = Vector{Any}(undef, length(jobs))
    sec_s = @elapsed Threads.@threads :greedy for q in eachindex(jobs)
        i, name = jobs[q]
        c, share = Dict(CONTAGION)[name]
        out[q] = sis(nets[i], c / s.radius; seed = seed * 10 + networks[i], runs = nruns, share)
    end
    x = Dict(zip(jobs, out))
    none = (; prevalence = NaN, stderr = NaN, extinct = NaN, surviving = NaN)
    skipped = (; value = NaN, stderr = NaN, method = :skipped, status = :skipped)
    return map(eachindex(nets)) do i
        sec_z = @elapsed z = [k in ks ? only(cycle_density(nets[i], s.degree, (KAPPAS[k],), seed * 10 + networks[i])) :
                              skipped for k in eachindex(KAPPAS)]
        join([split; seed; family(k); networks[i]; n; s.degree; s.radius; B[i];
              [v for (name, _) in CONTAGION for v in values(get(x, (i, name), none))];
              [v for a in z for v in (a.value, a.stderr, a.method, a.status)];
              sec_b / length(nets); sec_s / length(nets); sec_z], ",")
    end
end

# Column name => strings.
function read_table(file)
    lines = readlines(file)
    head = Base.split(lines[1], ",")
    cells = [Base.split(l, ",") for l in lines[2:end]]
    all(c -> length(c) == length(head), cells) || error("$file: rows of different lengths")
    return Dict(String(h) => [String(c[j]) for c in cells] for (j, h) in enumerate(head))
end
num(t, name) = parse.(Float64, t[name])

# Append sets 1:m to `file`, skipping those complete in it and first dropping any that an
# interruption cut short.
function append_sets(file, n, split, m; networks = 1:SETSIZE, kw...)
    isfile(file) || write(file, header() * "\n")
    lines, ncells = readlines(file), count(==(','), header())
    rows = filter(l -> count(==(','), l) == ncells, lines[2:end])
    endswith(read(file, String), "\n") || isempty(rows) || rows[end] != lines[end] || pop!(rows)
    id(l) = Base.split(l, ",")[2]
    counts = Dict{SubString{String}, Int}()
    foreach(l -> counts[id(l)] = get(counts, id(l), 0) + 1, rows)
    rows = filter(l -> counts[id(l)] == length(networks), rows)
    done = Set(id.(rows))
    write(file, join([header(); rows], "\n") * "\n")
    for k in 1:m
        string(set_seed(split, n, k)) in done && continue
        t = @elapsed new = set_rows(n, split, k; networks, kw...)
        open(io -> print(io, join(new, "\n") * "\n"), file, "a")
        println(basename(file), ": set $k of $m, ", round(t; digits = 1), " s")
        flush(stdout)
    end
end

# Recompute the first, middle and last saved sets of a file. Their seeds if everything but
# the times comes out identical, else none.
function reproduces(file, n, split; kw...)
    isfile(file) || return Int[]
    lines = readlines(file)[2:end]
    seeds = unique(parse(Int, Base.split(l, ",")[2]) for l in lines)
    isempty(seeds) && return seeds
    strip_times(l) = Base.split(l, ",")[1:(end - length(TIMES))]
    chosen = unique(seeds[[1, (1 + end) ÷ 2, end]])
    same = all(chosen) do seed
        k = seed - set_seed(split, n, 0)
        strip_times.(set_rows(n, split, k; kw...)) == strip_times.(filter(l -> startswith(l, "$split,$seed,"), lines))
    end
    return same ? chosen : Int[]
end

# The quantities the models use, centred within sets. `outcome` is a column of the table.
function centred(t, k, outcome = "prevalence_s2")
    set = parse.(Int, t["set"])
    all(==("ok"), t["status_$k"]) || error("log Zλ is not :ok for every network at κ = $(KAPPAS[k])")
    y = num(t, outcome)
    keep = [all(isfinite, y[set .== s]) for s in set]       # no surviving run: the set is left out
    set = set[keep]
    raw = reduce(hcat, [num(t, string(m))[keep] for m in MEASURES])
    return (; B = centre(raw, set), z = centre(num(t, "z_$k")[keep], set), y = centre(y[keep], set), set,
            family = t["family"][keep])
end

# log₁₀ of the estimated work of log Zλ for each network of the run, block by block with the
# method that would run (support only: λ changes the values, not the method's cost). Blocks
# within the limit are computed exactly; the others are sampled at a bounded cost.
function workload(file, ntrain, ntest, sizes)
    jobs = [(n, split, k) for n in sizes for (split, m) in ((:train, ntrain), (:test, ntest)) for k in 1:m]
    rows = Vector{Any}(undef, length(jobs))
    Threads.@threads :greedy for q in eachindex(jobs)
        n, split, k = jobs[q]
        s = matched_set(n, k, set_seed(split, n, k))
        rows[q] = map(enumerate([[s.base]; s.draws])) do (j, A)
            comp = PermanentalNetworks._scc(A)
            costs = map(unique(comp)) do c
                v = findall(==(c), comp)
                length(v) == 1 ? 1.0 : MatrixPermanents.plan(Float64.(A[v, v]) + I).cost
            end
            (; n, split, set = set_seed(split, n, k), network = j - 1,
             exact_work = sum(filter(<=(1e10), costs); init = 0.0), sampled_blocks = count(>(1e10), costs))
        end
    end
    all_rows = reduce(vcat, rows)
    write(file, join([join(keys(all_rows[1]), ","); [join(values(r), ",") for r in all_rows]], "\n") * "\n")
    return all_rows
end
