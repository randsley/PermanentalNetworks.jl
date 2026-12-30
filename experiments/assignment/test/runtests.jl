# julia --project=experiments -t auto experiments/assignment/test/runtests.jl
using Random, Test
include("../bethe.jl")

# Points in space with a Gaussian kernel, some of them far from all others.
function points_kernel(rng, n; spread, isolated = 0)
    x = spread .* randn(rng, n, 3)
    for i in 1:isolated
        x[i, :] .+= 12 * i
    end
    return [max(exp(-sum(abs2, x[i, :] .- x[j, :]) / 2), FLOOR) for i in 1:n, j in 1:n]
end

@testset "assignment marginals" begin
    @testset "Bethe marginals against MatrixPermanents" begin
        rng = Xoshiro(20261230)
        compared = 0
        for (n, repeats) in ((16, 60), (40, 12)), spread in (0.6, 1.2, 2.0), isolated in (0, 1, 3), _ in 1:repeats÷3
            M = points_kernel(rng, n; spread, isolated)
            r, p = bethe_marginals(M; fallback = false), bethe_permanent(M)
            @test r.status in (:fast, :split)
            @test sum_error(r.P) <= BETHE_SUMS && r.gap <= BETHE_GAP
            isolated > 0 && @test r.P[1, 1] > 1 - 1e-12
            p.converged || continue
            compared += 1
            @test maximum(abs, r.P .- p.beliefs) < 1e-6        # the protocol asks for 1e-3
        end
        @test compared >= 200
    end

    @testset "known answers" begin
        @test bethe_marginals(ones(6, 6)).P ≈ fill(1 / 6, 6, 6)
        @test bethe_marginals([3.0;;]).P == [1.0;;]
        # Two rows: Bethe puts everything on the heavier permutation (exact: 1/(1 + 0.49)).
        @test bethe_marginals([1 0.7; 0.7 1]).P ≈ [1 0; 0 1] atol = 1e-8
        # The case that MatrixPermanents 0.2.2 got wrong by 0.023.
        @test bethe_marginals([1 0.7 1e-6; 0.7 1 1e-6; 1e-6 1e-6 1]).P ≈ [1 0 0; 0 1 0; 0 0 1] atol = 1e-8
        # A 256-bit iteration of the same equations.
        M = [1.0 0.97 0.052 0.067; 0.97 1.0 0.07 0.041; 0.014 0.087 1.0 0.95; 0.098 0.061 0.37 1.0]
        @test bethe_marginals(M).P[1, :] ≈ [0.8769130049648883, 0.11876857876198911, 0.0021544343098443275, 0.0021639819632782806] atol = 1e-7
        # Row and column scaling changes nothing.
        r, c = [1e-3, 1.0, 50.0, 7.0], [2.0, 1e4, 1.0, 0.1]
        @test bethe_marginals(r .* M .* c').P ≈ bethe_marginals(M).P atol = 1e-7
    end

    @testset "nearly separate groups" begin
        @test _groups(Bool[1 1 0 0; 0 1 0 0; 0 0 1 0; 0 0 1 1]) == [[1, 2], [3, 4]]
        rng = Xoshiro(8)
        blocks = [points_kernel(rng, k; spread = 0.8) for k in (5, 7)]
        M = fill(1e-13, 12, 12)
        M[1:5, 1:5], M[6:12, 6:12] = blocks
        truth = zeros(12, 12)
        truth[1:5, 1:5], truth[6:12, 6:12] = [bethe_marginals(b).P for b in blocks]
        kw = (; maxiter = 2_000, settle = 40, rounds = 5)
        @test _split(M, truth; kw...).P ≈ truth atol = 1e-6
        # A wrong permutation as the state: solved apart, the groups contradict it.
        wrong = zeros(12, 12)
        for (i, j) in enumerate([2, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12])
            wrong[i, j] = 1
        end
        @test _split(M, wrong; kw...) === nothing
        # Too much belief between the groups.
        between(b) = truth .+ [i <= 5 < j ? b : 0.0 for i in 1:12, j in 1:12]
        @test _split(M, between(9e-10); kw...) !== nothing      # 7 × 9e-10 in a row
        @test _split(M, between(1e-7); kw...) === nothing       # linked: one group
    end

    @testset "zeros go to the package, bad input is refused" begin
        Z = [1.0 1 0; 0 1 1; 1 0 1]
        r = bethe_marginals(Z)
        @test r.status === :package && iszero(r.P[1, 3])
        @test bethe_marginals(Z; fallback = false).status === :failed
        @test_throws DimensionMismatch bethe_marginals(ones(2, 3))
        @test_throws ArgumentError bethe_marginals([1.0 -1; 1 1])
        @test_throws ArgumentError bethe_marginals([1.0 NaN; 1 1])
        # Too few sweeps is a failure, not an answer.
        hard = points_kernel(Xoshiro(3), 40; spread = 1.2)
        @test bethe_marginals(hard; attempts = ((warm = 0, memory = 5),), maxiter = 1, settle = 1, rounds = 1,
                              fallback = false).status === :failed
    end
end
