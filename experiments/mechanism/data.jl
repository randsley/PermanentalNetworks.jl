# One row per network, in files that grow by whole matched sets.

using Dates, Random
include("../contagion/data.jl")             # read_table, num

const M_TIMES = ("sec_features", "sec_sis", "sec_z", "sec_marginals")
const M_COLUMNS = ["split"; "set"; "family"; "network"; "n"; "degree"; "base_radius"; "s"; "lambda"; "beta";
                   string.(MEASURES)...; string.(FEATURES)...; "prevalence"; "stderr"; "extinct";
                   "z"; "zse"; "z_method"; "z_status"; "bethe"; "bethe_status"; "signed";
                   "occupancy"; "entropy"; "marginal_status"; M_TIMES...]

# The infection strength of a set, from a stream of its own.
strength(seed) = S_RANGE[1] + rand(Xoshiro(seed * 1_000 + 7)) * (S_RANGE[2] - S_RANGE[1])

# Network 0 is the base network. `margin`: also occupancy and entropy (never for the base).
function mech_rows(n, split, k; networks = 0:SETSIZE, margin = true, nruns = NRUNS, nsamples = NSAMPLES,
                   nmarginal = MARGINAL_SAMPLES)
    seed = mech_seed(split, n, k)
    m = matched_set(n, k, seed)
    s = strength(seed)
    λ, β = KAPPA / m.degree, s / m.radius
    nets = [j == 0 ? m.base : m.draws[j] for j in networks]
    sec_f = @elapsed F = [(measures(A), features(A), bethe_density(A, λ), signed_density(A, λ)) for A in nets]
    sims = Vector{Any}(undef, length(nets))
    sec_s = @elapsed Threads.@threads :greedy for i in eachindex(nets)
        sims[i] = sis(nets[i], β; seed = seed * 10 + networks[i], runs = nruns)
    end
    return map(eachindex(nets)) do i
        A, own = nets[i], seed * 10 + networks[i]
        sec_z = @elapsed z = only(cycle_density(A, m.degree, (KAPPA,), own; nsamples))
        occ, ent, status = NaN, NaN, :skipped
        sec_m = @elapsed if margin && networks[i] != 0
            r = marginals(A; λ, seed = own, nsamples = nmarginal, maxwork = MARGINAL_WORK)
            occ, ent, status = occupancy(r) / n, configuration_entropy(r) / n, r.partition.status
        end
        b, f, bethe, sgn = F[i]
        join([split; seed; family(k); networks[i]; n; m.degree; m.radius; s; λ; β; b; f; sims[i].prevalence;
              sims[i].stderr; sims[i].extinct; z.value; z.stderr; z.method; z.status; bethe.value; bethe.status; sgn;
              occ; ent; status; sec_f / length(nets); sec_s / length(nets); sec_z; sec_m], ",")
    end
end

# Append sets 1:m to `file`, skipping those complete in it and first dropping any cut short.
function append_mech(file, n, split, m; networks = 0:SETSIZE, kw...)
    head = join(M_COLUMNS, ",")
    text = isfile(file) ? read(file, String) : head * "\n"
    startswith(text, head * "\n") || error("$file: other columns than this code writes")
    whole = text[1:findlast('\n', text)]                          # an unfinished line goes
    lines = Base.split(whole, "\n"; keepempty = false)[2:end]
    id(l) = Base.split(l, ",")[2]
    held = Dict{SubString{String}, Int}()
    foreach(l -> held[id(l)] = get(held, id(l), 0) + 1, lines)
    lines = filter(l -> held[id(l)] == length(networks), lines)
    done = Set(id.(lines))
    write(file * ".tmp", join([head; lines], "\n") * "\n")
    mv(file * ".tmp", file; force = true)
    for k in 1:m
        string(mech_seed(split, n, k)) in done && continue
        t = @elapsed new = mech_rows(n, split, k; networks, kw...)
        open(io -> print(io, join(new, "\n") * "\n"), file, "a")
        println(basename(file), ": set $k of $m, ", round(t; digits = 1), " s")
        flush(stdout)
    end
end

# The table as numbers, for the models. Any value that failed stops the analysis.
function mech_data(t; base = false)
    w = findall((t["network"] .== "0") .== base)
    v(name) = num(t, name)[w]
    for c in ("z_status", "bethe_status"), i in w
        t[c][i] == "ok" || error("$c is $(t[c][i]) for set $(t["set"][i]), network $(t["network"][i])")
    end
    M(names) = reduce(hcat, [v(string(f)) for f in names])
    d = (; set = parse.(Int, t["set"][w]), family = t["family"][w], s = v("s"), λ = v("lambda"), β = v("beta"),
         B = M(MEASURES), F = M(FEATURES), z = v("z"), bethe = v("bethe"), signed = v("signed"),
         occupancy = v("occupancy"), entropy = v("entropy"), prevalence = v("prevalence"))
    for name in (:B, :F, :z, :bethe, :prevalence)
        all(isfinite, d[name]) || error("$name has values that are not finite")
    end
    return d
end
