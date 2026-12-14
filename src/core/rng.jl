# Seeds for this package's own sampling: one Random.Xoshiro stream per fixed block of
# work, seeded from (seed, block) by SplitMix64, so results depend only on the inputs,
# the sample counts and the seed, not on the number of threads.

function _splitmix64(x::UInt64)
    x += 0x9e3779b97f4a7c15
    z = x
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

_block_seed(seed::UInt64, b::Integer) = _splitmix64(seed ⊻ _splitmix64(UInt64(b)))

_block_rng(seed::UInt64, b::Integer) = Random.Xoshiro(_block_seed(seed, b))

# A given seed, or a fresh one (returned, so the run can be repeated).
_resolve_seed(seed::Nothing) = rand(Random.RandomDevice(), UInt64)
_resolve_seed(seed::Integer) = seed % UInt64
