using Random, Test
include("../settle.jl")

# The best disjoint cycles, by trying every set of edges.
function best_cycles(E, V, n)
    best, chosen, out, in = Ref(0.0), Int[], falses(n), falses(n)
    function extend(k)
        if k > length(E)
            out == in && (best[] = max(best[], settled(E, V, chosen, n)))
            return
        end
        extend(k + 1)
        a, b = E[k]
        if !out[a] && !in[b]
            out[a] = in[b] = true
            push!(chosen, k)
            extend(k + 1)
            pop!(chosen)
            out[a] = in[b] = false
        end
    end
    extend(1)
    return best[]
end

@testset "clearing" begin
    # 1→2→3→1 settles 3 on each edge; 3→4 is on no cycle.
    r = window_totals([(1, 2, 5.0), (2, 3, 3.0), (3, 1, 4.0), (3, 4, 9.0)])
    @test r.split ≈ 9 && r.onecycle_lower ≈ 9 && r.onecycle_upper ≈ 9
    @test r.gross == 21 && r.twofirm == 0 && r.largest == 3 && r.components == 1
    # A hub with two partners: both pairs settle when split, one with one cycle per firm.
    r = window_totals([(1, 2, 5.0), (2, 1, 5.0), (1, 3, 1.0), (1, 3, 1.0), (3, 1, 2.0)])
    @test r.split ≈ 14 && r.twofirm == 14 && r.onecycle_lower ≈ 10 && r.onecycle_upper ≈ 10
    # Five firms: reciprocal chain (no longer cycle), then closed to a ring.
    chain = [(a, b, 1.0) for i in 1:4 for (a, b) in ((i, i + 1), (i + 1, i))]
    @test window_totals(chain).size5to20 == 1 && window_totals(chain).longcycle == 0
    @test window_totals([chain; (5, 1, 1.0)]).longcycle == 1

    @testset "bounds against enumeration, grid = $grid" for grid in (4, 40)
        rng = Xoshiro(grid)
        for _ in 1:40
            E = [(a, b) for a in 1:5 for b in 1:5 if a != b && rand(rng) < 0.5]
            isempty(E) && continue
            V = exp.(2 .* randn(rng, length(E)))
            lower, upper = onecycle_bounds(E, V, 5; grid)
            best = best_cycles(E, V, 5)
            @test lower <= best * (1 + 1e-6) + 1e-9
            @test best <= upper * (1 + 1e-6) + 1e-9
            @test upper <= split_settlement(E, V, 5) * (1 + 1e-6) + 1e-9 || length(unique(V)) > grid
        end
    end
end
