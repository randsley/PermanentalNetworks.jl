@testset "Multilayer coupling" begin

C2 = [0 1; 1 0]

@testset "LayeredNetwork validation" begin
    @test_throws "without identity_policy" LayeredNetwork([C2, C2]; identity_links = [(1, 1) => (2, 1)])
    @test_throws "must be 2×2" LayeredNetwork([C2, C2], Dict((1, 2) => [1 0 0; 0 0 0]))
    @test_throws "belong in layers[1]" LayeredNetwork([C2, C2], Dict((1, 1) => C2))
    @test_throws "numbered 1 to 2" LayeredNetwork([C2, C2], Dict((1, 3) => C2))
    @test_throws "layer 2: A[1, 1]" LayeredNetwork([C2, [1 0; 0 0]])
    @test_throws "non-negative" LayeredNetwork([C2, C2], Dict((1, 2) => [0 -1; 0 0]))
    @test_throws "in different layers" LayeredNetwork([C2, C2]; identity_links = [(1, 1) => (1, 2)],
                                                      identity_policy = :forbid)
    @test_throws "needs identity_weight" LayeredNetwork([C2, C2]; identity_links = [(1, 1) => (2, 1)],
                                                        identity_policy = :allow)
    @test_throws "already an edge" LayeredNetwork([C2, C2], Dict((2, 1) => [1 0; 0 0]);
                                                  identity_links = [(1, 1) => (2, 1)],
                                                  identity_policy = :allow, identity_weight = 1)
    @test_throws "no vertex 3" LayeredNetwork([C2, C2]; identity_links = [(1, 3) => (2, 1)],
                                              identity_policy = :forbid)
    @test_throws "need identity_links" LayeredNetwork([C2, C2]; identity_policy = :forbid)
end

@testset "supra_adjacency" begin
    L = LayeredNetwork([C2, [0 1 0; 0 0 1; 1 0 0]], Dict((2, 1) => [0 0; 0 2; 0 0]))
    S = supra_adjacency(L)
    @test size(S) == (5, 5)
    @test S[1:2, 1:2] == C2 && S[3:5, 3:5] == [0 1 0; 0 0 1; 1 0 0]
    @test S[supra_index(L, 2, 2), supra_index(L, 1, 2)] == 2
    @test sum(S) == 2 + 3 + 2
    forbid = LayeredNetwork([C2, C2]; identity_links = [(1, 1) => (2, 1)], identity_policy = :forbid)
    @test supra_adjacency(forbid) == [C2 zeros(Int, 2, 2); zeros(Int, 2, 2) C2]
    @test supra_adjacency(LayeredNetwork([sparse(C2), C2])) isa SparseMatrixCSC
    @test_throws ArgumentError supra_index(L, 3, 1)
end

# Random layers and cross blocks; `oneway` puts every cross edge from a lower to a
# higher layer.
function rand_layered(rng, sizes; oneway = false, p = 0.4)
    layers = [rand_digraph(rng, n; p) for n in sizes]
    cross = Dict{Tuple{Int, Int}, Matrix{Int}}()
    for l in eachindex(sizes), m in eachindex(sizes)
        l == m && continue
        oneway && l > m && continue
        cross[(l, m)] = [rand(rng) < 0.3 ? rand(rng, 1:3) : 0 for _ in 1:sizes[l], _ in 1:sizes[m]]
    end
    return LayeredNetwork(layers, cross)
end

@testset "Φ against enumeration; Φ ≥ 0" begin
    rng = Xoshiro(31)
    for trial in 1:20, λ in (1 // 2, 2)
        L = rand_layered(rng, rand(rng, [[3, 3], [2, 3, 2], [4, 3]]))
        c = coupling(L; λ, method = :exact)
        S = supra_adjacency(L)
        ref = log(ref_Z(S, λ)) - sum(log(ref_Z(A, λ)) for A in L.layers)
        @test c.Phi ≈ ref atol = 1e-12
        @test c.Phi >= -1e-12
        @test c.exact && c.loglower == c.logupper == c.Phi && c.logstderr == 0
    end
end

@testset "Φ = 0 exactly without cross-layer cycles" begin
    rng = Xoshiro(32)
    for trial in 1:20
        L = rand_layered(rng, [3, 4, 2]; oneway = true)
        c = coupling(L; λ = 1.5)
        @test c.Phi === 0.0 && c.method === :structural && c.exact
        @test all(iszero, values(c.cross_marginals))
        S = supra_adjacency(L)
        @test logpartition(S; λ = 1.5, method = :exact).logZ ≈
              sum(logpartition(A; λ = 1.5, method = :exact).logZ for A in L.layers)
    end
    # Edges both ways between layers, but on no cycle: 1 → 3 and 4 → 2, with no path
    # from 3 to 4 in layer 2.
    L = LayeredNetwork([C2, [0 0; 1 0]], Dict((1, 2) => [1 0; 0 0], (2, 1) => [0 0; 0 1]))
    @test coupling(L; λ = 1).Phi === 0.0
    # Add 3 → 4: now 1 → 3 → 4 → 2 → 1 is a cycle across layers.
    L = LayeredNetwork([C2, [0 1; 1 0]], Dict((1, 2) => [1 0; 0 0], (2, 1) => [0 0; 0 1]))
    @test coupling(L; λ = 1).Phi > 0
end

@testset "∂Φ/∂log A_e = p_e for cross-layer edges" begin
    rng = Xoshiro(33)
    for trial in 1:5
        layers = [rand_digraph_float(rng, 3; p = 0.6), rand_digraph_float(rng, 3; p = 0.6)]
        cross = Dict((1, 2) => rand(rng, 3, 3) .* (rand(rng, 3, 3) .< 0.5),
                     (2, 1) => rand(rng, 3, 3) .* (rand(rng, 3, 3) .< 0.5))
        L = LayeredNetwork(layers, cross)
        λ = 0.8
        c = coupling(L; λ, method = :exact, marginal_method = :exact)
        for ((l, m), B) in cross, j in 1:3, i in 1:3
            iszero(B[i, j]) && continue
            h = 1e-5
            Φ(t) = begin
                B2 = copy(B); B2[i, j] *= exp(t)
                cr = copy(cross); cr[(l, m)] = B2
                coupling(LayeredNetwork(layers, cr); λ, method = :exact, marginals = false).Phi
            end
            @test (Φ(h) - Φ(-h)) / 2h ≈ c.cross_marginals[(l, m)][i, j] atol = 1e-7
        end
    end
end

@testset "identity links" begin
    L = LayeredNetwork([C2, C2]; identity_links = [(1, 2) => (2, 1)], identity_policy = :allow,
                       identity_weight = 0.5)
    c = coupling(L; λ = 1, method = :exact)
    # Configurations: ∅, 1↔2, 3↔4, 2↔3 (0.25), 1↔2 + 3↔4 → Z = 4.25; layers 2 × 2.
    @test c.Phi ≈ log(4.25 / 4)
    @test c.cross_marginals[(1, 2)][2, 1] ≈ 0.25 / 4.25
    forbid = LayeredNetwork([C2, C2]; identity_links = [(1, 2) => (2, 1)], identity_policy = :forbid)
    @test coupling(forbid; λ = 1).Phi === 0.0
end

@testset "approximate parts: independent seeds, combined uncertainty" begin
    rng = Xoshiro(34)
    L = rand_layered(rng, [5, 5])
    c = coupling(L; λ = 1, method = :sis, nsamples = 2000, marginals = false, seed = 7)
    @test !c.exact
    @test c.loglower <= c.logupper && c.loglower >= 0
    @test c.logstderr ≈ sqrt(c.joint.logstderr^2 + sum(p.logstderr^2 for p in c.layers))
    seeds = [c.joint.seed; [p.seed for p in c.layers]]
    @test allunique(seeds)
    @test coupling(L; λ = 1, method = :sis, nsamples = 2000, marginals = false, seed = 7).Phi == c.Phi
    ex = coupling(L; λ = 1, method = :exact, marginals = false)
    @test c.loglower - 1e-9 <= ex.Phi <= c.logupper + 1e-9
    @test abs(c.Phi - ex.Phi) <= 6 * c.logstderr + 1e-9
end

end
