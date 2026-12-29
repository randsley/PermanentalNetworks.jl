# The ideal Bose gas in a harmonic trap: per(I + A) at the particles' positions, integrated
# over the positions, must give the exact canonical results. In one dimension these are
# known in closed form: with u = βħω, N bosons have Z_N = e^{-Nu/2} ∏_{k≤N} 1/(1 - e^{-ku}).
# Nothing is sampled: the integrands are sums of Gaussians, for which an equally spaced
# grid converges faster than any power of the step.
@testset "ideal Bose gas, N = $N, βħω = $u" for (N, u) in ((2, 0.5), (3, 1.5), (3, 2.5), (4, 3.0))
    Z1(k) = 1 / (2 * sinh(k * u / 2))
    Z(n) = exp(-n * u / 2) / prod(1 - exp(-k * u) for k in 1:n; init = 1.0)
    density(x) = sqrt(tanh(u / 2) / π) * exp(-tanh(u / 2) * x^2)      # of one particle
    φ(x) = exp(-u / 2) * π^(-1 / 4) * exp(-x^2 / 2) / sqrt(Z1(1) * density(x))

    # The Gaussians' precisions lie between 2tanh(u/2) and 2coth(u/2).
    h = π / sqrt(28 * coth(u / 2))
    R = 7 / sqrt(2 * tanh(u / 2))
    grid = -R:h:(R + h)

    z = 0.0                 # mean of per(I + A) over independent positions
    occ = 0.0               # ... of per(I + A) times the occupancy
    cyc = zeros(N)          # ... times the expected number of cycles of each length
    worm = 0.0              # ... times the sum that gives the condensate of N + 1 particles
    for idx in Iterators.product(ntuple(_ -> eachindex(grid), N)...)
        issorted(idx) || continue           # the others are relabellings of these
        copies = factorial(N) ÷ prod(factorial(count(==(i), idx)) for i in unique(idx))
        x = [grid[i] for i in idx]
        A = [i == j ? 0.0 : exp(-(x[i] - x[j])^2 / (2 * sinh(u))) for i in 1:N, j in 1:N]
        m = marginals(A; λ = 1, method = :exact)
        w = copies * prod(h * density(xi) for xi in x) * exp(m.logZ)
        G = [m.P[i, j] / (i == j ? 1 : A[i, j]) for i in 1:N, j in 1:N]
        z += w
        occ += w * occupancy(m)
        cyc += w * cycle_lengths(A; λ = 1).expected
        worm += w * dot(φ.(x), G, φ.(x))
    end

    @test z * Z1(1)^N / factorial(N) ≈ Z(N) rtol = 1e-9
    @test N - occ / z ≈ Z1(1) * Z(N - 1) / Z(N) rtol = 1e-9
    # Length 1 counts loops only, and A has none: those particles are the idle ones.
    @test cyc[1] == 0
    @test cyc[2:N] / z ≈ [Z1(k) * Z(N - k) / (k * Z(N)) for k in 2:N] rtol = 1e-9
    # Particles in the ground state among N + 1.
    n0 = sum(exp(-k * u / 2) * Z(N + 1 - k) for k in 1:(N + 1)) / Z(N + 1)
    @test Z(N) / Z(N + 1) * (exp(-u / 2) + worm / z) ≈ n0 rtol = 1e-9
end
