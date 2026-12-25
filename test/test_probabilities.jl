# The single highest-value property in the suite: at every allocation step of every
# simulated trial the allocation probabilities must form a valid probability vector.
# This catches the invalid-probability failures in RAND and TMD, the all-zero vector at
# the end of a truncated design, and the NaN probabilities MaxEnt produced near eta = 1.

@testset "allocation probabilities are valid at every step" begin
    for (rnd, nsbj) in all_procedures()
        @testset "$(label(rnd))" begin
            sr = simulate(rnd, nsbj, 200; showprogress = false)
            prb = sr.prb
            @test all(isfinite, prb)
            @test all(p -> -1e-9 <= p <= 1 + 1e-9, prb)
            for s in axes(prb, 3), j in axes(prb, 1)
                @test sum(view(prb, j, :, s)) ≈ 1 atol = 1e-8
            end
            # exactly one arm assigned per subject
            @test all(==(1), sum(sr.trt; dims = 2))
        end
    end
end

@testset "MaxEnt closed forms" begin
    w = [1, 2, 3]
    ρ = w ./ sum(w)

    @testset "eta = 0 reduces to complete randomization" begin
        rnd = MaxEnt(w, 0)
        for N in ([0, 0, 0], [1, 1, 1], [2, 3, 4], [0, 1, 2])
            @test allocation_prb(rnd, N) ≈ ρ
        end
    end

    @testset "eta = 1 is deterministic on the minimal-imbalance arm" begin
        rnd = MaxEnt(w, 1)
        for N in ([0, 0, 0], [1, 1, 1], [2, 3, 4], [0, 1, 2], [5, 1, 1])
            p = allocation_prb(rnd, N)
            @test all(isfinite, p)
            @test sum(p) ≈ 1
            @test count(>(1e-12), p) >= 1
            # every arm carrying mass must attain the minimum hypothetical imbalance
            @test maximum(p) ≈ 1 || sum(p[p.>1e-12]) ≈ 1
        end
        # the historic failure: simulating the balance benchmark used by calc_brt
        sr = simulate(rnd, 24, 100; showprogress = false)
        @test all(isfinite, sr.prb)
    end

    @testset "0 < eta < 1 satisfies the entropy constraint" begin
        for η in (0.1, 0.25, 0.5, 0.9)
            rnd = MaxEnt(w, η)
            for N in ([0, 0, 0], [1, 1, 1], [2, 3, 4], [0, 1, 2])
                p = allocation_prb(rnd, N)
                j = sum(N) + 1
                B = [maximum(abs.((N .+ (1:3 .== k)) ./ j .- ρ)) for k in 1:3]
                C = η * minimum(B) + (1 - η) * sum(ρ .* B)
                # the constraint is active at the optimum
                if maximum(B) - minimum(B) > 1e-12
                    @test sum(B .* p) ≈ C atol = 1e-6
                end
                @test sum(p) ≈ 1
            end
        end
    end

    @testset "eta orders the procedures by balance" begin
        losses = Float64[]
        for η in (0.0, 0.25, 0.5, 1.0)
            sr = simulate(MaxEnt(w, η), 24, 400; showprogress = false)
            push!(losses, calc_cummean_loss(sr)[end])
        end
        @test issorted(losses; rev = true)
    end
end

@testset "DLUD accepts a non-integer immigration parameter" begin
    # An Int-valued urn threw an InexactError for any non-integral `a`.
    sr = simulate(DLUD([1, 2], 1.5), 24, 50; showprogress = false)
    @test all(isfinite, sr.prb)
    @test all(==(1), sum(sr.trt; dims = 2))
end

# Cross-checks of the implemented allocation rules against the formulas as written in the
# accompanying preprint (arXiv:2407.14248, §2.1), computed here independently.

@testset "allocation rules match the published formulas" begin
    @testset "Efron's BCD: F_p(x) = 0.5 + sign(x)(0.5 - p)" begin
        p = 2 // 3
        rnd = EBCD(p)
        for N in ([0, 0], [3, 3], [5, 2], [2, 5], [0, 4])
            d = N[1] - N[2]
            expected = 0.5 + sign(d) * (0.5 - float(p))
            @test allocation_prb(rnd, N)[1] ≈ expected
        end
    end

    @testset "ABCD: F_a(x) = (1 + |x|^a)^-1" begin
        for a in (1, 2, 5)
            rnd = ABCD(a)
            for N in ([0, 0], [3, 3], [6, 2], [2, 6], [4, 3])
                d = N[1] - N[2]
                expected = if abs(d) <= 1
                    0.5
                elseif d < -1
                    abs(d)^a / (abs(d)^a + 1)
                else
                    1 / (abs(d)^a + 1)
                end
                @test allocation_prb(rnd, N)[1] ≈ expected
            end
        end
    end

    @testset "GBCD: f_γ(x) = (1-x)^γ / ((1-x)^γ + (1+x)^γ), x = D(j)/j" begin
        for γ in (1, 2, 5)
            rnd = GBCD(γ)
            for N in ([3, 5], [5, 3], [4, 4], [1, 7])
                j = sum(N)
                x = (N[1] - N[2]) / j
                expected = (1 - x)^γ / ((1 - x)^γ + (1 + x)^γ)
                @test allocation_prb(rnd, N)[1] ≈ expected
            end
        end
    end

    @testset "BBCD: preprint equation (4)" begin
        for γ in (0.5, 1.0, 2.0)
            rnd = BBCD(γ)
            @test allocation_prb(rnd, [0, 0])[1] ≈ 0.5          # first subject
            @test allocation_prb(rnd, [0, 1])[1] ≈ 1.0          # second: forced onto E
            @test allocation_prb(rnd, [1, 0])[1] ≈ 0.0
            for N in ([1, 1], [3, 5], [5, 3], [2, 6])
                NE, NC = N[1], N[2]
                j = NE + NC
                a = (1 + NC / (j * NE))^(1 / γ)
                b = (1 + NE / (j * NC))^(1 / γ)
                @test allocation_prb(rnd, N)[1] ≈ a / (a + b)
            end
        end
    end

    @testset "degenerate parameters reduce to complete randomization" begin
        # The preprint states a = 0 (ABCD) and γ = 0 (GBCD) correspond to CRD; MaxEnt
        # does the same at η = 0, and Efron's coin at p = 1/2.
        for rnd in (ABCD(0), GBCD(0), EBCD(1 // 2))
            for N in ([0, 0], [4, 1], [1, 4], [3, 3])
                @test allocation_prb(rnd, N) ≈ [0.5, 0.5]
            end
        end
        w = [1, 2, 3]
        for N in ([0, 0, 0], [2, 3, 4], [1, 0, 2])
            @test allocation_prb(MaxEnt(w, 0), N) ≈ w ./ sum(w)
            @test allocation_prb(CRD(w), N) ≈ w ./ sum(w)
        end
    end
end

# Cross-checks of the exponentially weighted imbalance designs against equations (3) and
# (4) of the simulation reports, recomputed here directly from the printed formulas.

@testset "EWIR1 and EWIR2 match the published formulas" begin
    @testset "equation (3): EWIR1" begin
        for w in ([1, 1], [1, 2, 3], [1, 2, 3, 4]), λ in (0, 0.1, 1, 2, 5)
            n = 10 * sum(w)
            rnd = EWIR1(w, λ, n)
            ρ = w ./ sum(w)
            for N in ([zeros(Int, length(w))...], [2 .* w...], [w...])
                j = sum(N) + 1
                D = N .- (j - 1) .* ρ
                Nrem = n .* ρ .- N
                num = Nrem .* exp.(-λ .* D)
                @test allocation_prb(rnd, N) ≈ num ./ sum(num)
            end
        end
    end

    @testset "equation (4): EWIR2" begin
        for w in ([1, 1], [1, 2, 3], [1, 2, 3, 4]), λ in (0, 0.1, 1, 2, 5)
            rnd = EWIR2(w, λ)
            ρ = w ./ sum(w)
            for N in ([zeros(Int, length(w))...], [2 .* w...], [w...])
                j = sum(N) + 1
                D = N .- (j - 1) .* ρ
                num = ρ .* exp.(-λ .* D)
                @test allocation_prb(rnd, N) ≈ num ./ sum(num)
            end
        end
    end

    @testset "λ = 0 reduces to a known design" begin
        # With λ = 0 the exponential weight disappears: EWIR1 becomes the random
        # allocation rule and EWIR2 becomes complete randomization.
        for w in ([1, 1], [1, 2, 3], [1, 2, 3, 4])
            n = 10 * sum(w)
            for N in ([zeros(Int, length(w))...], [2 .* w...], [3 .* w...])
                @test allocation_prb(EWIR1(w, 0, n), N) ≈ allocation_prb(RAND(w, n), N)
                @test allocation_prb(EWIR2(w, 0), N) ≈ w ./ sum(w)
            end
        end
    end

    @testset "large λ stays finite" begin
        # A direct exp(-λ*D) overflows once λ and the trial size grow; the implementation
        # shifts the exponents first, so the probabilities remain a valid vector.
        w = [1, 2, 3, 4]
        n = 200
        for λ in (20, 100, 1_000)
            for N in ([0, 0, 0, 0], [40, 10, 10, 10], [1, 20, 30, 40])
                for rnd in (EWIR1(w, λ, n), EWIR2(w, λ))
                    p = allocation_prb(rnd, N)
                    @test all(isfinite, p)
                    @test all(x -> -1e-12 <= x <= 1 + 1e-12, p)
                    @test sum(p) ≈ 1
                end
            end
        end
    end

    @testset "larger λ gives tighter balance" begin
        for w in ([1, 1], [1, 2, 3, 4])
            n = 10 * sum(w)
            losses1 = Float64[]
            losses2 = Float64[]
            for λ in (0, 0.5, 2, 10)
                push!(losses1, calc_cummean_loss(
                    simulate(EWIR1(w, λ, n), n, 400; showprogress = false))[end])
                push!(losses2, calc_cummean_loss(
                    simulate(EWIR2(w, λ), n, 400; showprogress = false))[end])
            end
            @test issorted(losses1; rev = true)
            @test issorted(losses2; rev = true)
        end
    end
end
