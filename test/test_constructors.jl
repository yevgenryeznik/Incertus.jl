@testset "constructor validation" begin
    @testset "target allocation" begin
        @test_throws ArgumentError CRD(Int[])
        @test_throws ArgumentError CRD([1, 0])
        @test_throws ArgumentError CRD([1, -2])
        @test_throws ArgumentError PBD([0.5, 0.5], 2)      # non-integer target
        @test_throws ArgumentError BUD([1.5, 2.5], 2)
        @test_throws ArgumentError EBCD([1, 2], 2 // 3)    # unequal allocation
        @test_throws ArgumentError EBCD([1, 1, 1], 2 // 3) # more than two arms
        @test_throws ArgumentError TBD([1, 1, 1], 12)
        @test_throws ArgumentError EUD([1, 2], 3)
    end

    @testset "procedure parameters" begin
        @test_throws ArgumentError EBCD(0.4)               # p < 0.5
        @test_throws ArgumentError EBCD(1.1)               # p > 1
        @test_throws ArgumentError ABCD(-1)                # a < 0
        @test_throws ArgumentError GBCD(-1)                # gamma < 0
        @test_throws ArgumentError BSD(0)                  # degenerate: assigns everyone to arm 2
        @test_throws ArgumentError BSD(-1)
        @test_throws ArgumentError BCDWIT(2 // 3, 0)
        @test_throws ArgumentError EUD(0)
        @test_throws ArgumentError BUD(0)
        @test_throws ArgumentError PBD(0)
        @test_throws ArgumentError MWUD(0)
        @test_throws ArgumentError DBCD(0)
        @test_throws ArgumentError DLUD(0)
        @test_throws ArgumentError BBCD(0)
        @test_throws ArgumentError MaxEnt(-0.1)
        @test_throws ArgumentError MaxEnt(1.5)
        @test_throws ArgumentError EWIR1(-1, 24)          # lambda < 0
        @test_throws ArgumentError EWIR2(-0.5)
        @test EWIR1(0, 24) isa EWIR1                      # lambda = 0 is admissible
        @test EWIR2(0) isa EWIR2
    end

    @testset "sample size compatible with the target allocation" begin
        # RAND allocates exactly n*w_k/sum(w) subjects to arm k, so n must be a multiple
        # of sum(w). Without this check the procedure produced negative probabilities
        # partway through roughly a third of all sequences.
        @test_throws ArgumentError RAND([1, 2], 10)
        @test_throws ArgumentError TMD([1, 2], 10)
        @test RAND([1, 2], 12) isa RAND
        @test TMD([1, 2], 12) isa TMD
        @test_throws ArgumentError EWIR1([1, 2], 2, 10)    # n not a multiple of sum(w)
        @test EWIR1([1, 2], 2, 12) isa EWIR1
        @test EWIR2([1, 2], 2) isa EWIR2                   # EWIR2 needs no sample size
        @test_throws ArgumentError EWIR1(2, 0)             # n must be positive
        @test_throws ArgumentError TBD(11)                 # odd sample size
        @test_throws ArgumentError RAND(0)
    end

    @testset "simulating beyond a design's sample size" begin
        @test_throws ArgumentError simulate(RAND(20), 30, 10; showprogress = false)
        @test_throws ArgumentError simulate(TBD(20), 30, 10; showprogress = false)
        @test_throws ArgumentError simulate(TMD(20), 30, 10; showprogress = false)
        @test_throws ArgumentError simulate(EWIR1(2, 20), 30, 10; showprogress = false)
        # EWIR2 does not depend on the sample size, so any length is fine
        @test simulate(EWIR2(2), 30, 5; showprogress = false) isa SimulatedRandomization
        # simulating a prefix of the trial remains legitimate
        @test simulate(RAND(20), 10, 5; showprogress = false) isa SimulatedRandomization
    end

    @testset "target allocation is simplified consistently" begin
        for rnd in (CRD([2, 4]), PBD([2, 4], 2), BUD([2, 4], 2), DLUD([2, 4], 2),
                    MWUD([2, 4], 4), DBCD([2, 4], 2), MaxEnt([2, 4], 0.5),
                    EWIR1([2, 4], 2, 24), EWIR2([2, 4], 2))
            @test rnd.target == [1, 2]
        end
    end

    @testset "labels are distinct and informative" begin
        @test label(CRD()) == "CRD"
        @test label(RAND(20)) == "RAND(20)"          # the sample size must appear
        @test label(RAND(40)) == "RAND(40)"
        @test label(EBCD(2 // 3)) == "EBCD(2/3)"
        @test label(BCDWIT(2 // 3, 3)) == "BCDWIT(2/3, 3)"
        @test label(EWIR1(0.5, 50)) == "EWIR1(0.5, 50)"   # the sample size distinguishes
        @test label(EWIR1(0.5, 100)) == "EWIR1(0.5, 100)"
        @test label(EWIR2(0.5)) == "EWIR2(0.5)"
        @test label(MWUD(2.001)) != label(MWUD(2.004))
        @test_throws ArgumentError simulate([RAND(20), RAND(20)], 10, 2; showprogress = false)
    end
end
