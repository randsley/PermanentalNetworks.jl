# Run after `using Graphs` (inside the "Graphs extension" testset). Graphs names are
# qualified through the module because `using Graphs` happened inside @eval.
let G = Base.require(Base.PkgId(Base.UUID("86223c79-3864-5bf0-83f7-82e725a168b6"), "Graphs"))
    g = Base.invokelatest(G.SimpleDiGraph, 3)
    for (u, v) in ((1, 2), (2, 3), (3, 1), (2, 1))
        Base.invokelatest(G.add_edge!, g, u, v)
    end
    W = [0 2 0; 3 0 1; 1 0 0]
    w(u, v) = W[u, v]
    @test_throws "nothing is inferred" Base.invokelatest(logpartition, g; λ = 1)
    @test Base.invokelatest(logpartition, g; λ = 0.5, weight = w).logZ ≈
          logpartition(W; λ = 0.5).logZ
    @test Base.invokelatest(marginals, g; λ = 0.5, weight = w).P ≈ marginals(W; λ = 0.5).P
    ug = Base.invokelatest(G.path_graph, 3)
    @test_throws "both_directions = true" Base.invokelatest(logpartition, ug; λ = 1, weight = (u, v) -> 1)
    @test Base.invokelatest(logpartition, ug; λ = 1, weight = (u, v) -> 1,
                            both_directions = true).logZ ≈ log(3)
    cross = Dict((1, 2) => [1 0 0; 0 0 0; 0 0 0], (2, 1) => [1 0 0; 0 0 0; 0 0 0])
    c = Base.invokelatest(coupling, [g, g], cross; λ = 0.5, weight = w)
    ref = coupling(LayeredNetwork([W, W], cross); λ = 0.5)
    @test c.Phi ≈ ref.Phi && c.cross_marginals[(1, 2)] ≈ ref.cross_marginals[(1, 2)]
    @test_throws "2 layers" Base.invokelatest(coupling, [g, g], cross; λ = 1, weight = [w])
end
