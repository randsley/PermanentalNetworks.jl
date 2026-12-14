@testset "Temporal snapshots" begin

@testset "ContactEvents validation" begin
    @test_throws "same length" ContactEvents([1, 2], [2], [0.0, 1.0])
    @test_throws "self-contact" ContactEvents([1], [1], [0.0])
    @test_throws "outside 1:2" ContactEvents([1], [3], [0.0]; n = 2)
    @test_throws "not finite" ContactEvents([1], [2], [Inf])
    @test_throws "duration -1.0" ContactEvents([1], [2], [0.0]; duration = [-1.0])
    @test_throws "weight 0" ContactEvents([1], [2], [0.0]; weight = [0])
    @test_throws "give n" ContactEvents(Int[], Int[], Float64[])
    ev = ContactEvents(Int[], Int[], Float64[]; n = 3, provenance = (source = "test",))
    @test length(ev) == 0 && ev.provenance.source == "test"
    @test snapshot(ev, (0, 1); semantics = :standing) == spzeros(Int, 3, 3)
end

@testset "window convention" begin
    # Instantaneous events at 0, 1, 2; one lasting [3, 5).
    ev = ContactEvents([1, 2, 3, 1], [2, 3, 1, 3], [0.0, 1.0, 2.0, 3.0];
                       duration = [0.0, 0.0, 0.0, 2.0])
    snap(w) = Matrix(snapshot(ev, w; semantics = :standing))
    @test snap((0, 1)) == [0 1 0; 0 0 0; 0 0 0]        # t0 included, t1 excluded
    @test snap((1, 2)) == [0 0 0; 0 0 1; 0 0 0]
    @test snap((4.9, 6)) == [0 0 1; 0 0 0; 0 0 0]      # [3, 5) meets [4.9, 6)
    @test snap((5, 6)) == zeros(Int, 3, 3)             # but not [5, 6)
    @test snap((2.5, 3.5)) == [0 0 1; 0 0 0; 0 0 0]
end

@testset "aggregation and layers" begin
    ev = ContactEvents([1, 1, 2], [2, 2, 1], [0.0, 1.0, 2.0]; weight = [2.0, 3.0, 1.0],
                       layer = [1, 2, 1])
    @test_throws "layer = :all" snapshot(ev, (0, 3); semantics = :standing)
    @test Matrix(snapshot(ev, (0, 3); semantics = :standing, layer = :all)) == [0 5; 1 0]
    @test Matrix(snapshot(ev, (0, 3); semantics = :standing, layer = :all, aggregate = :max)) == [0 3; 1 0]
    @test Matrix(snapshot(ev, (0, 3); semantics = :standing, layer = :all, aggregate = :count)) == [0 2; 1 0]
    @test Matrix(snapshot(ev, (0, 3); semantics = :standing, layer = 1)) == [0 2; 1 0]
    @test_throws "aggregate" snapshot(ev, (0, 3); semantics = :standing, layer = 1, aggregate = :mean)
    plain = ContactEvents([1], [2], [0.0])
    @test_throws "no layers" snapshot(plain, (0, 1); semantics = :standing, layer = 1)
end

@testset "semantics" begin
    ev = ContactEvents([1, 2], [2, 1], [0.0, 1.0])
    err = try
        snapshot(ev, (0, 2); semantics = :sequential); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("need not respect time order", err.msg)
    @test occursin("arborescences", err.msg)
    @test_throws "time order" window_sensitivity(ev, [(0, 2)]; λ = 1, semantics = :sequential)
    @test_throws "semantics must be :standing" snapshot(ev, (0, 2); semantics = :whatever)
    @test_throws UndefKeywordError snapshot(ev, (0, 2))
    @test_throws "t0 < t1" snapshot(ev, (2, 0); semantics = :standing)
end

@testset "window_sensitivity" begin
    rng = Xoshiro(41)
    K = 60
    src, dst = rand(rng, 1:7, K), rand(rng, 1:7, K)
    keep = src .!= dst
    ev = ContactEvents(src[keep], dst[keep], sort(10 .* rand(rng, count(keep))); n = 7)
    ws = [(0.0, w) for w in (1.0, 2.5, 5.0, 10.0)]
    rows = window_sensitivity(ev, ws; λ = 0.7, semantics = :standing)
    @test length(rows) == 4
    for (r, w) in zip(rows, ws)
        A = snapshot(ev, w; semantics = :standing)
        @test r.logZ ≈ logpartition(A; λ = 0.7, method = :exact).logZ
        @test r.occupancy ≈ occupancy(marginals(A; λ = 0.7, method = :exact))
        @test r.occupancy_fraction ≈ r.occupancy / 7
        @test r.nedges == nnz(A) && r.window == w && r.exact
    end
    @test issorted([r.nevents for r in rows])
    @test issorted([r.logZ for r in rows])    # nested windows only add edges
end

end
