cumulative_numbers(sr, s) = cumsum(Int.(view(sr.trt, :, :, s)); dims = 1)

@testset "structural guarantees of the designs" begin
    @testset "maximum tolerated imbalance is never exceeded" begin
        for (rnd, mti) in ((BSD(3), 3), (BCDWIT(2 // 3, 3), 3), (EUD(3), 3),
                           (BSD(1), 1), (EUD(2), 2))
            sr = simulate(rnd, 60, 300; showprogress = false)
            worst = 0
            for s in axes(sr.trt, 3)
                N = cumulative_numbers(sr, s)
                worst = max(worst, maximum(abs.(N[:, 1] .- N[:, 2])))
            end
            @test worst <= mti
        end
    end

    @testset "PBD achieves the target exactly at every block boundary" begin
        for (w, λ) in (([1, 1], 2), ([1, 2, 3], 2), ([1, 2], 1))
            bs = λ * sum(w)
            nsbj = 4 * bs
            sr = simulate(PBD(w, λ), nsbj, 100; showprogress = false)
            for s in axes(sr.trt, 3)
                N = cumulative_numbers(sr, s)
                for m in 1:4
                    @test N[m*bs, :] == m .* λ .* w
                end
            end
        end
    end

    @testset "RAND and TMD attain the target allocation exactly at n" begin
        for w in ([1, 1], [1, 2], [1, 2, 3])
            n = 6 * sum(w)
            for rnd in (RAND(w, n), TMD(w, n))
                sr = simulate(rnd, n, 100; showprogress = false)
                expected = (n ÷ sum(w)) .* w
                for s in axes(sr.trt, 3)
                    N = cumulative_numbers(sr, s)
                    @test N[end, :] == expected
                end
            end
        end
    end

    @testset "TBD: complete randomization, then forced balance" begin
        n = 20
        sr = simulate(TBD(n), n, 200; showprogress = false)
        for s in axes(sr.trt, 3)
            N = cumulative_numbers(sr, s)
            @test N[end, :] == [n ÷ 2, n ÷ 2]
        end
        # a fair coin is tossed while neither arm has reached n/2
        @test sr.prb[1, 1, 1] == 0.5
    end

    @testset "BUD keeps the imbalance bounded" begin
        w, λ = [1, 2, 3], 2
        sr = simulate(BUD(w, λ), 60, 200; showprogress = false)
        W = sum(w)
        ρ = w ./ W
        worst = 0.0
        for s in axes(sr.trt, 3)
            N = cumulative_numbers(sr, s)
            for j in axes(N, 1)
                worst = max(worst, maximum(abs.(N[j, :] .- j .* ρ)))
            end
        end
        @test worst <= λ * W      # bounded by one block's worth of imbalance
    end
end

@testset "allocation ratio preserving (ARP) property" begin
    w = [1, 2, 3]
    ρ = w ./ sum(w)
    nsim = 4_000

    @testset "ARP procedures" begin
        for rnd in (CRD(w), PBD(w, 2), BUD(w, 2), MWUD(w, 4), DLUD(w, 2))
            sr = simulate(rnd, 24, nsim; showprogress = false)
            arp = eval_arp(sr)
            @test arp.ρ ≈ ρ
            # Monte Carlo error at this many runs is well under 0.01.
            @test max_arp_deviation(arp) < 0.03
        end
    end

    @testset "procedures known not to be ARP" begin
        # DBCD and MaxEnt are documented in the literature as lacking the ARP property;
        # these are characterization tests of that departure.
        for rnd in (DBCD(w, 2), MaxEnt(w, 1))
            sr = simulate(rnd, 24, nsim; showprogress = false)
            @test max_arp_deviation(eval_arp(sr)) > 0.03
        end
    end

    @testset "CRD is ARP by construction" begin
        sr = simulate(CRD(w), 10, 50; showprogress = false)
        arp = eval_arp(sr)
        @test max_arp_deviation(arp) ≈ 0 atol = 1e-12
    end
end

@testset "two-arm equal allocation agrees with the general formulation" begin
    @test CRD().target == CRD([1, 1]).target
    a = simulate(CRD(), 20, 200, 7; showprogress = false)
    b = simulate(CRD([1, 1]), 20, 200, 7; showprogress = false)
    @test a.trt == b.trt
    @test a.prb == b.prb
end

@testset "assignments decodes the one-hot representation" begin
    sr = simulate(PBD(2), 8, 3; showprogress = false)
    seq = assignments(sr)
    @test length(seq) == 8
    @test all(k -> k in (1, 2), seq)
    for j in 1:8
        @test sr.trt[j, seq[j], 1] == 1
    end
    @test_throws ArgumentError assignments(sr; run = 99)
end

@testset "EWIR1 attains the target allocation exactly at n" begin
    # EWIR1 weights the numbers of subjects still to be allocated, so an arm that has
    # reached its target sample size is never assigned again.
    for w in ([1, 1], [1, 2], [1, 2, 3, 4]), λ in (0, 1, 5)
        n = 6 * sum(w)
        sr = simulate(EWIR1(w, λ, n), n, 100; showprogress = false)
        expected = (n ÷ sum(w)) .* w
        for s in axes(sr.trt, 3)
            N = cumulative_numbers(sr, s)
            @test N[end, :] == expected
            @test all(N[j, k] <= expected[k] for j in axes(N, 1), k in axes(N, 2))
        end
    end
end

@testset "EWIR2 is allocation ratio preserving only at λ = 0" begin
    w = [1, 2, 3]
    ρ = w ./ sum(w)
    # At λ = 0 the design is complete randomization, so it is ARP exactly.
    sr = simulate(EWIR2(w, 0), 24, 2_000; showprogress = false)
    @test max_arp_deviation(eval_arp(sr)) ≈ 0 atol = 1e-12
    # With λ > 0 the probabilities respond to the realized imbalance, so they depart.
    sr = simulate(EWIR2(w, 2), 24, 2_000; showprogress = false)
    @test max_arp_deviation(eval_arp(sr)) > 0
end
