# Exchange cycles in a Bose gas

At low temperature, identical bosons exchange places in cycles. For bosons that don't interact,
the weights of these cycles are exactly those of ``Z_λ`` at ``λ = 1``. The exact averages are
known for any number of particles, so this is also a check of the package against physics. Here
we watch the cycles grow as a trapped gas condenses.

## From particles to a network

Take ``N`` bosons in a three-dimensional harmonic trap of frequency ``ω`` at temperature ``T``,
with ``u = ħω / k_B T`` and lengths in units of ``\sqrt{ħ/mω}``. Let ``K(x, y)`` be the
propagator of one particle in imaginary time and ``Z_1`` its partition function. Summing over
all ways to exchange the particles gives

```math
Z_N = \frac{1}{N!} \int \operatorname{per}[K(x_i, x_j)] \, dx
    = \frac{Z_1^N}{N!} \, \bigl\langle \operatorname{per}(I + A(x)) \bigr\rangle,
\qquad
A_{ij} = \frac{K(x_i, x_j)}{\sqrt{K(x_i, x_i) K(x_j, x_j)}}
       = \exp\left(-\frac{|x_i - x_j|^2}{2 \sinh u}\right),
```

for ``i ≠ j``. The average is over independent positions with density ``K(x, x) / Z_1``. The
square roots cancel in every permutation, since each particle appears once as a row and once as
a column. So the particles are the vertices, an edge says how easily two of them exchange, and an
idle vertex is a particle that exchanges with nobody.

```jldoctest bose
julia> using PermanentalNetworks, LinearAlgebra, Random

julia> overlap(x, u) = [i == j ? 0.0 : exp(-sum(abs2, x[:, i] - x[:, j]) / (2sinh(u)))
                        for i in axes(x, 2), j in axes(x, 2)];
```

## The exact answer

The total over all positions depends only on the lengths of the cycles: a cycle of ``k``
particles contributes ``Z_1(ku)``, as one particle at a temperature ``k`` times lower. This gives
the recursion ``Z_n = \frac{1}{n} \sum_{k=1}^{n} Z_1(ku) Z_{n-k}`` (Borrmann and Franke 1993), and
the expected number of cycles of length ``k`` is ``Z_1(ku) Z_{N-k} / (k Z_N)``. We measure
energies from the ground state, which changes no average:

```jldoctest bose
julia> Z1(u) = (1 - exp(-u))^-3;

julia> function partition_functions(N, u)
           Z = [1.0]                                   # Z[n + 1] is for n particles
           for n in 1:N
               push!(Z, sum(Z1(k * u) * Z[n - k + 1] for k in 1:n) / n)
           end
           return Z
       end;

julia> function exact_cycles(N, u)
           Z = partition_functions(N, u)
           return [Z1(k * u) * Z[N - k + 1] / (k * Z[N + 1]) for k in 1:N]
       end;
```

In a large trap the gas condenses below ``k_B T_c = ħω \, (N / ζ(3))^{1/3}``. A gas of 10
particles has no sharp transition, but ``T_c`` still sets the scale. The share of the particles
that exchange, and the share in cycles of more than 5:

```jldoctest bose
julia> N = 10;

julia> u(t) = cbrt(1.2020569 / N) / t;                 # t = T / Tc

julia> for t in (2.0, 1.2, 0.8, 0.4)
           share = exact_cycles(N, u(t)) .* (1:N) / N
           println(t, "  ", round.((sum(share[2:N]), sum(share[6:N])); digits = 3))
       end
2.0  (0.017, 0.0)
1.2  (0.076, 0.0)
0.8  (0.24, 0.007)
0.4  (0.719, 0.285)
```

At high temperature hardly any particle exchanges. The first exchanges are in pairs; long cycles
carry a real share only well below ``T_c``.

## What the network adds

The recursion averages over all positions. The permanent gives the exchanges for *given*
positions, such as one snapshot of a simulation. To compare the two we need positions of a Bose
gas. These are not independent, because bosons bunch together, but they can be drawn exactly:
pick the cycle lengths from the recursion, then the particles of each cycle as a closed Gaussian
chain.

```jldoctest bose
julia> function positions(rng, N, u)
           Z = partition_functions(N, u)
           x = zeros(3, 0)
           while (n = N - size(x, 2)) > 0
               r, k = rand(rng) * n * Z[n + 1], 1      # length of the next particle's cycle
               while k < n && (r -= Z1(k * u) * Z[n - k + 1]) > 0
                   k += 1
               end
               Q = zeros(k, k)                         # precision matrix of the chain
               for i in 1:k
                   j = mod1(i + 1, k)
                   Q[i, i] += 2coth(u)
                   Q[i, j] -= 1 / sinh(u)
                   Q[j, i] -= 1 / sinh(u)
               end
               x = [x (cholesky(Symmetric(Q)).U \ randn(rng, k, 3))']
           end
           return x
       end;
```

The positions are kept and the cycles forgotten. [`cycle_lengths`](@ref) then finds the expected
cycles at each snapshot, over all ``10!`` permutations, and their average must agree with the
recursion. The comparison leaves out lengths expected less than once in all the draws. Their
average rests on snapshots that a sample this size rarely contains, so its standard error can't
be trusted:

```jldoctest bose
julia> function sampled_cycles(rng, N, u; draws = 1000)
           c = [cycle_lengths(overlap(positions(rng, N, u), u); λ = 1).expected for _ in 1:draws]
           average = sum(c) / draws
           stderr = sqrt.(sum(d -> (d - average) .^ 2, c) / draws^2)
           return average, stderr
       end;

julia> rng = Xoshiro(1);

julia> for t in (1.2, 0.8, 0.4)
           average, stderr = sampled_cycles(rng, N, u(t))
           exact = exact_cycles(N, u(t))
           common = [k for k in 2:N if 1000 * exact[k] > 1]
           println(t, "  ", common, "  ", all(abs.(average - exact)[common] .< 4stderr[common]))
       end
1.2  [2, 3, 4]  true
0.8  [2, 3, 4, 5, 6, 7]  true
0.4  [2, 3, 4, 5, 6, 7, 8, 9, 10]  true
```

Length 1 is left out: `cycle_lengths` counts only loops there, and the particles that don't
exchange are idle vertices, whose number is `N` less the [`occupancy`](@ref).

## The condensate

The condensate is the share of the particles in the ground state. More generally, it is the
largest eigenvalue of the one-body density matrix, divided by ``N`` (Penrose and Onsager 1956).
That matrix comes from cutting one cycle open, and an open path from ``j`` to ``i`` has weight

```math
G_{ij} = \frac{\operatorname{per}\bigl((I + A) \text{ without row } i \text{ and column } j\bigr)}
              {\operatorname{per}(I + A)} = \frac{p_{ij}}{A_{ij}} \quad (i ≠ j),
\qquad G_{ii} = p_{ii},
```

which [`marginals`](@ref) supplies. Adding a particle in the ground state ``ψ_0`` to ``N - 1``
others gives

```math
\frac{N_0}{N} = \frac{Z_{N-1}}{N Z_N}
  \Bigl\langle 1 + \sum_{i,j} φ_i φ_j G_{ij} \Bigr\rangle_{N-1},
\qquad φ_i = \frac{ψ_0(x_i)}{\sqrt{K(x_i, x_i)}},
```

while the recursion gives ``N_0 = \sum_k Z_{N-k} / Z_N``. In code, with the constants of ``φ``
worked out:

```jldoctest bose
julia> function condensate_term(x, u)
           A = overlap(x, u)
           P = marginals(A; λ = 1).P
           G = [i == j ? P[i, i] : P[i, j] / A[i, j] for i in axes(A, 1), j in axes(A, 2)]
           φ = [(1 - exp(-2u))^(3/4) * exp(-(1 - tanh(u / 2)) * sum(abs2, y) / 2)
                for y in eachcol(x)]
           return 1 + dot(φ, G, φ)
       end;

julia> for t in (1.2, 0.8, 0.4)
           Z = partition_functions(N, u(t))
           exact = sum(Z[1:N]) / (N * Z[N + 1])
           s = [condensate_term(positions(rng, N - 1, u(t)), u(t)) for _ in 1:200]
           s *= Z[N] / (N * Z[N + 1])
           average = sum(s) / 200
           stderr = sqrt(sum(abs2, s .- average)) / 200
           println(t, "  ", round(exact; digits = 3), "  ", abs(average - exact) < 4stderr)
       end
1.2  0.051  true
0.8  0.192  true
0.4  0.778  true
```

The share of exchanging particles is not the condensate: at ``0.8\,T_c`` 24 % of the particles
exchange and 19 % are condensed, but at ``1.2\,T_c`` it is 7.6 % and 5.1 %. The two also differ in
kind, since short cycles need only two particles close together.

## What it does not say

* **Interactions are left out.** A repulsion between two particles depends on where both of them
  go, so it weighs pairs of exchanges, and the sum is no longer a permanent of one matrix.
* **``λ`` is not an interaction strength.** With ``N`` fixed, a factor ``λ`` for each exchanging
  particle is the same as a factor ``1/λ`` for each idle one, whatever the lengths of the cycles.
  Averaged over positions, the repulsion within a cycle does contain such a factor, but the rest
  of the interaction is not small beside it.
* **The averages need no permanent.** The recursion is far cheaper. The network is for what depends
  on the positions, and `cycle_lengths` is limited to about 20 particles that can all exchange.
