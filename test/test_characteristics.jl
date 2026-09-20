@testset "operating characteristics" begin
    @testset "forcing index calibration" begin
        # FI == 0 for complete randomization, by definition.
        sr = simulate(CRD(), 20, 100; showprogress = false)
        @test all(x -> isapprox(x, 0; atol = 1e-12), calc_fi(sr))

        # FI == 1 for permuted blocks of size 2 at even allocation steps. This pins down
        # the factor of 4 in the normalization.
        sr = simulate(PBD(1), 20, 200; showprogress = false)
        fi = calc_fi(sr)
        @test fi[20] ≈ 1 atol = 1e-8
        @test fi[2] ≈ 1 atol = 1e-8
    end

    @testset "deterministic assignments" begin
        # CRD and Efron's BCD never assign with probability one.
        for rnd in (CRD(), EBCD(2 // 3), CRD([1, 2, 3]))
            sr = simulate(rnd, 20, 200; showprogress = false)
            @test all(x -> isapprox(x, 0; atol = 1e-12), calc_cummean_pda(sr))
        end
        # PBD and the MTI designs must force assignments sometimes.
        for rnd in (PBD(1), BSD(1))
            sr = simulate(rnd, 20, 200; showprogress = false)
            @test calc_cummean_pda(sr)[end] > 0
        end
    end

    @testset "correct guesses" begin
        # Under CRD both guessing strategies are no better than a coin toss.
        sr = simulate(CRD(), 40, 3_000; showprogress = false)
        @test calc_cummean_epcg(sr, "C")[end] ≈ 0.5 atol = 0.03
        @test calc_cummean_epcg(sr, "MP")[end] ≈ 0.5 atol = 0.03
        # A permuted block design is highly predictable.
        sr = simulate(PBD(1), 40, 1_000; showprogress = false)
        @test calc_cummean_epcg(sr, "C")[end] > 0.7
        @test_throws ArgumentError calc_cummean_epcg(sr, "nonsense")
    end

    @testset "imbalance characteristics are consistent with one another" begin
        sr = simulate(EBCD(2 // 3), 30, 500; showprogress = false)
        abs_imb = calc_expected_abs_imb(sr)
        var_imb = calc_variance_of_imb(sr)
        max_imb = calc_expected_max_abs_imb(sr)
        final = calc_final_imb(sr)

        @test length(abs_imb) == 30
        @test length(final) == 500
        @test all(>=(0), abs_imb)
        @test all(>=(0), var_imb)
        # E[max |D(i)|] over the first j steps is non-decreasing and dominates E|D(j)|
        @test issorted(max_imb)
        @test all(max_imb .>= abs_imb .- 1e-10)
        # Jensen: E[D^2] >= (E|D|)^2
        @test all(var_imb .>= abs_imb .^ 2 .- 1e-10)
        @test Statistics.mean(abs.(final)) ≈ abs_imb[end] atol = 1e-10
    end

    @testset "balance-randomness trade-off" begin
        rnd = [CRD(), PBD(2), BSD(3), EBCD(2 // 3)]
        sr = simulate(rnd, 20, 300; showprogress = false)
        brt = calc_brt(sr)
        @test size(brt) == (20, 4)
        M = Matrix(DataFrames.DataFrame(brt))
        @test all(isfinite, M)
        @test all(>=(0), M)

        # multi-arm: normalized against the CRD and MaxEnt(1) benchmarks
        w = [1, 2, 3]
        ref = brt_reference(w, 20, 300; showprogress = false)
        sr = simulate([CRD(w), PBD(w, 1), MWUD(w, 4)], 20, 300; showprogress = false)
        brt = calc_brt(sr; reference = ref)
        M = Matrix(DataFrames.DataFrame(brt))
        @test all(isfinite, M)          # never NaN, whatever the benchmarks do
        @test all(>=(0), M)
    end

    @testset "vector methods return an OperatingCharacteristic" begin
        sr = simulate([CRD(), PBD(2)], 12, 100; showprogress = false)
        for f in (calc_expected_abs_imb, calc_variance_of_imb, calc_expected_max_abs_imb,
                  calc_cummean_loss, calc_cummean_pda, calc_fi)
            oc = f(sr)
            @test oc isa OperatingCharacteristic
            @test names(oc) == ["CRD", "PBD(2)"]
            @test size(oc) == (12, 2)
            @test DataFrames.DataFrame(oc) isa DataFrames.DataFrame
        end
        oc = calc_final_imb(sr)
        @test size(oc) == (100, 2)

        groups, values = long(oc)
        @test length(groups) == length(values) == 200
        labels, M = as_matrix(oc)
        @test labels == ["CRD", "PBD(2)"]
        @test size(M) == (2, 100)
    end
end

@testset "marker subsampling" begin
    # Markers must stay legible at any trial size: a marker on every allocation step
    # merges into a band once the trial has more than a few dozen subjects.
    @test Incertus._marker_sizes(8, 3, 1) == fill(5.0, 8)          # few points: mark all
    for n in (40, 200, 1000), nseries in (1, 4, 7), i in 1:nseries
        ms = Incertus._marker_sizes(n, nseries, i)
        @test length(ms) == n
        @test ms[1] > 0                                            # legend shows the shape
        @test all(x -> x == 0.0 || x == 5.0, ms)
        drawn = count(>(0), ms)
        @test 8 <= drawn <= 26                                     # ~12 markers per series
    end
    # successive series interleave rather than overlap
    a = Incertus._marker_sizes(200, 4, 1)
    b = Incertus._marker_sizes(200, 4, 2)
    @test findall(>(0), a) != findall(>(0), b)
    # subscripted series labels need no LaTeX dependency
    @test Incertus._subscript(1) == "₁"
    @test Incertus._subscript(12) == "₁₂"
    @test Incertus._subscript(0) == "₀"

    # shapes cycle and are distinct within one cycle
    shapes = [Incertus._marker_shape(i) for i in 1:10]
    @test length(unique(shapes)) == 10
    @test Incertus._marker_shape(11) == Incertus._marker_shape(1)
end

@testset "plotting API" begin
    sr = simulate([CRD(), PBD(2)], 12, 50; showprogress = false)
    final_imb = calc_final_imb(sr)
    brt = calc_brt(sr)

    # The recipes are defined unconditionally; the two named plots live in the package
    # extension and are stubs until Plots and StatsPlots are loaded.
    @test isdefined(Incertus, :imbalance_violin)
    @test isdefined(Incertus, :brt_heatmap)
    @test_throws ErrorException imbalance_violin(final_imb)
    @test_throws ErrorException brt_heatmap(brt)

    # Incertus must not define or export the names that belong to Plots/StatsPlots.
    for name in (:plot, :heatmap, :violin)
        @test !(name in names(Incertus))
    end

    # The reshaping helpers the extension is built on.
    labels, M = as_matrix(final_imb)
    @test labels == ["CRD", "PBD(2)"]
    @test size(M) == (2, 50)
    groups, values = long(final_imb)
    @test length(groups) == length(values) == 100
end
