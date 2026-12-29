# julia --project=experiments -t auto experiments/contagion/test/runtests.jl
#
# The experiment's code on inputs whose answer is known. Uses no network of the experiment.

using Test
include("../settings.jl")
include("../networks.jl")
include("../sis.jl")
include("../analysis.jl")
include("../data.jl")
include("../run.jl")
include("../report.jl")
include("../../../benchmark/provenance.jl")

@testset "contagion experiment" begin

@testset "settings" begin
    s = [set_seed(sp, n, k) for n in SIZES for (sp, m) in
         ((:train, NTRAIN), (:test, NTEST), (:pilot, NPILOT), (:planted, NTRAIN + NTEST)) for k in 1:m]
    @test allunique(s)
    @test all(m % 4 == 0 for m in (NTRAIN, NTEST, NPILOT))         # equal family numbers
    @test round.(rmse_gain.([1.0, 2, 5, 10]); digits = 2) == [0.50, 1.01, 2.53, 5.13]
end

@testset "families: degree and reciprocity" begin
    for fam in FAMILIES
        nets, chance = [[base_network(fam, 50, 4.5, r, Xoshiro(s)) for s in 1:150] for r in (0.4, 0.0)]
        @test mean(sum(A) / 50 for A in nets) ≈ 4.5 atol = 0.1
        share(N) = sum(sum(A .* A') for A in N) / sum(sum, N)
        @test share(nets) ≈ 0.4 + 0.6share(chance) atol = 0.03    # r on top of chance
        @test all(A -> iszero(diag(A)) && all(in((0, 1)), A), nets)
    end
    v(fam) = mean(var(vec(sum(base_network(fam, 50, 4.5, 0.0, Xoshiro(s)); dims = 2))) for s in 1:60)
    @test v(:heavy) > 1.5v(:even)
    c(fam) = mean(clustering(base_network(fam, 50, 4.5, 0.0, Xoshiro(s))) for s in 1:60)
    @test c(:smallworld) > 1.5c(:even) && c(:community) > 1.5c(:even)
end

@testset "measures on known networks" begin
    ring = [Int(j == mod1(i + 1, 6)) for i in 1:6, j in 1:6]
    m = Dict(zip(MEASURES, measures(ring)))
    @test m[:edges] == 6 && m[:reciprocated] == 0 && m[:triangles] == 0 && m[:dead_ends] == 0
    @test m[:radius] ≈ 1 && m[:largest_scc] == 6 && m[:clustering] == 0
    path = [Int(j == i + 1) for i in 1:5, j in 1:5]
    p = Dict(zip(MEASURES, measures(path)))
    @test p[:largest_scc] == 1 && p[:dead_ends] == 2 && p[:radius] < 1e-6
    two = kron([1 0; 0 1], ones(Int, 5, 5) - I)                    # two separate cliques
    two[5, 6] = 1
    l = communities(two)
    @test length(unique(l)) == 2 && length(unique(l[1:5])) == 1 && length(unique(l[6:10])) == 1
    @test assortativity(two, l) > 0.9
    @test clustering(ones(Int, 4, 4) - I) == 1 && measures(ones(Int, 4, 4) - I)[3] == 8
    @test length(MEASURES) == 11 && MEASURES[end] === :radius
end

@testset "matched sets" begin
    s = matched_set(50, 2, 999_000_002)
    @test length(s.draws) == SETSIZE && s.draws == matched_set(50, 2, 999_000_002).draws
    @test !any(==(s.base), s.draws) && s.radius ≈ spectral_radius(s.base)
    z = only(cycle_density(s.draws[1], s.degree, (10.0,), 1))
    @test z.value > 0 && z.status === :ok
end

@testset "SIS against the master equation" begin
    rng = Xoshiro(4)
    zs = Float64[]
    for (n, β, b, h) in ((2, 1.0, 0.0, 2.0), (3, 1.5, 1.0, 3.0), (5, 0.8, 1.0, 5.0), (6, 1.2, 2.0, 6.0))
        A = [Int(i != j && rand(rng) < 0.6) for i in 1:n, j in 1:n]
        e = sis_exact(A, β; burnin = b, horizon = h)
        x = sis(A, β; runs = 40_000, seed = n, burnin = b, horizon = h)
        push!(zs, (x.prevalence - e.prevalence) / x.stderr,
              (x.extinct - e.extinct) / sqrt(e.extinct * (1 - e.extinct) / 40_000))
    end
    @test all(abs.(zs) .< 4) && sqrt(mean(abs2, zs)) < 2
    # No edges: the prevalence is e^{−t}, and direction matters.
    none = sis_exact(zeros(Int, 3, 3), 1.0; burnin = 0.0, horizon = 1.0)
    @test none.prevalence ≈ 1 - exp(-1) && none.extinct ≈ (1 - exp(-1))^3
    star = [Int(i == 1 && j > 1) for i in 1:5, j in 1:5]            # 1 infects the rest
    hub, sink = [sis_exact(B, 2.0; burnin = 1.0, horizon = 3.0) for B in (star, star')]
    @test hub.prevalence > sink.prevalence
    x = sis(star, 2.0; runs = 40_000, seed = 9, burnin = 1.0, horizon = 3.0)
    @test abs(x.prevalence - hub.prevalence) < 4x.stderr < hub.prevalence - sink.prevalence
    acyclic = [Int(j == i + 1) for i in 1:20, j in 1:20]
    dead = sis(acyclic, 1.0; runs = 50, seed = 1, burnin = 60.0, horizon = 80.0)
    @test dead.prevalence == 0 && dead.extinct == 1 && isnan(dead.surviving)   # extinct counts as 0
    a = sis(star, 2.0; runs = 20, seed = 3)
    @test a.prevalence === sis(star, 2.0; runs = 20, seed = 3).prevalence
end

@testset "linear models" begin
    rng = Xoshiro(5)
    set = repeat(1:60; inner = 5)
    X = centre(randn(rng, 300, 3) .+ 10 .* set, set)
    @test maximum(abs, [mean(X[set .== s, c]) for s in 1:60, c in 1:3]) < 1e-9
    y = X * [1.0, -2.0, 0.0]
    m = ridge(X, y, 1e-12)
    @test predict(m, X) ≈ y rtol = 1e-6
    σ = vec(sqrt.(mean(abs2, X; dims = 1)))                         # against the closed form
    Z = X ./ σ'
    @test ridge(X, y, 0.3).β ≈ (Z'Z / 300 + 0.3I) \ (Z'y / 300)
    fold = pool_folds(set, NFOLDS, 1)
    @test all(length(unique(fold[set .== s])) == 1 for s in 1:60)
    @test ordering(y, y, set) == 1 && ordering(-y, y, set) == 0
    V(g, lo, hi) = verdict2((; gain = g, lo, hi))
    @test V(-1, -2, -0.5) === :worse && V(0.5, -0.1, 1) === :not_established
    @test V(0.8, 0.2, 1.5) === :below_minimum && V(1.5, 1.1, 2) === :supported
    @test V(2.5, 0.9, 4) === :supported && V(2.5, 1.1, 4) === :strong
end

@testset "rehearsal of the main run" begin
    # 20 and 25 vertices: other seeds than the experiment's. No result is shown.
    stem, whole = joinpath(mktempdir(), "cut"), joinpath(mktempdir(), "whole")
    kw = (; ntrain = 12, ntest = 12, sizes = (20, 25), nruns = 400)
    quiet(f) = redirect_stdout(f, devnull)
    quiet(() -> main_run(whole, ["Package" => "one"]; kw...))
    # Interrupted within a set, then continued: the same files, times aside.
    write_header(stem * ".txt", "test", ["Package" => "one"])
    file = stem * "-n20-train.csv"
    quiet(() -> append_sets(file, 20, :train, 5; nruns = 400))
    text = read(file, String)
    write(file, text[1:(end - 700)])
    @test length(readlines(file)) < 26
    quiet(() -> main_run(stem, ["Package" => "one"]; kw...))
    bare(f) = [Base.split(l, ",")[1:(end - length(TIMES))] for l in readlines(f)]
    names = filter(endswith(".csv"), readdir(dirname(whole)))
    @test length(names) == 8
    for f in names
        g = joinpath(dirname(stem), replace(f, "whole" => "cut"))
        @test bare(joinpath(dirname(whole), f)) == bare(g)
    end
    # Other revisions go on only if they reproduce what is saved.
    quiet(() -> main_run(stem, ["Package" => "two"]; kw...))
    @test occursin("reproduce exactly", read(stem * ".txt", String))
    @test_throws "do not reproduce" quiet(() -> main_run(stem, ["Package" => "three"]; kw..., nruns = 31))
    # Only the chosen κ is computed outside the training sets.
    k = Int(num(read_table(stem * "-kappa.csv"), "index")[1])
    test = read_table(stem * "-n20-test.csv")
    @test all(j -> all(isnan, num(test, "z_$j")) == (j != k), eachindex(KAPPAS))
    @test sort(unique(test["split"])) == ["test"] && length(test["set"]) == 60
    quiet(() -> report(stem; sizes = (20, 25), nboot = 50, nperm = 4))
    s = read_table(stem * "-summary.csv")
    @test length(s["analysis"]) == 14 && all(isfinite, num(s, "gain"))
end

end
