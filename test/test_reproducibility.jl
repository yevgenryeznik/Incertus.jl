@testset "reproducibility and RNG hygiene" begin
    @testset "identical seeds give identical output" begin
        a = simulate(EBCD(2 // 3), 20, 50, 2024; showprogress = false)
        b = simulate(EBCD(2 // 3), 20, 50, 2024; showprogress = false)
        @test a.trt == b.trt
        @test a.prb == b.prb
    end

    @testset "different seeds give different output" begin
        a = simulate(EBCD(2 // 3), 20, 50, 1; showprogress = false)
        b = simulate(EBCD(2 // 3), 20, 50, 2; showprogress = false)
        @test a.trt != b.trt
    end

    @testset "results do not depend on the number of threads" begin
        a = simulate(MWUD([1, 2, 3], 4), 20, 64, 99; threaded = false, showprogress = false)
        b = simulate(MWUD([1, 2, 3], 4), 20, 64, 99; threaded = true, showprogress = false)
        @test a.trt == b.trt
        @test a.prb == b.prb
    end

    @testset "the global RNG is left untouched" begin
        Random.seed!(1234)
        expected = rand(5)
        Random.seed!(1234)
        simulate(PBD(2), 20, 100; showprogress = false)
        @test rand(5) == expected
    end

    @testset "guessing-strategy metrics are reproducible" begin
        sr = simulate(BSD(3), 20, 200; showprogress = false)
        @test calc_cummean_epcg(sr, "C") == calc_cummean_epcg(sr, "C")
        @test calc_cummean_epcg(sr, "MP") == calc_cummean_epcg(sr, "MP")
        @test calc_cummean_epcg(sr, "C"; seed = 1) != calc_cummean_epcg(sr, "C"; seed = 2)
    end

    @testset "common random numbers across procedures" begin
        # The same seed drives every procedure in a vectorized call, which is a variance
        # reduction device when comparing designs.
        rnd = [CRD(), PBD(2)]
        sr = simulate(rnd, 20, 50, 7; showprogress = false)
        solo = simulate(CRD(), 20, 50, 7; showprogress = false)
        @test sr[1].trt == solo.trt
    end
end
