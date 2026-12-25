# Procedures exercised by the generic property tests.
#
# Each entry is (procedure, nsbj): procedures parameterized by the trial size must be
# simulated at that size.

two_arm_equal_procedures() = [
    (CRD(), 24),
    (PBD(2), 24),
    (RAND(24), 24),
    (TBD(24), 24),
    (EBCD(2 // 3), 24),
    (ABCD(2), 24),
    (GBCD(2), 24),
    (BSD(3), 24),
    (BCDWIT(2 // 3, 3), 24),
    (BUD(2), 24),
    (EUD(3), 24),
    (BBCD(0.5), 24),
    (MWUD(4), 24),
    (DBCD(2), 24),
    (MaxEnt(0.5), 24),
    (DLUD(2), 24),
    (TMD(24), 24),
    (EWIR1(2, 24), 24),
    (EWIR2(2), 24),
]

multi_arm_procedures() = [
    (CRD([1, 2, 3]), 24),
    (PBD([1, 2, 3], 2), 24),
    (RAND([1, 2, 3], 24), 24),
    (BUD([1, 2, 3], 2), 24),
    (MWUD([1, 2, 3], 4), 24),
    (DBCD([1, 2, 3], 2), 24),
    (MaxEnt([1, 2, 3], 0.5), 24),
    (MaxEnt([1, 2, 3], 1), 24),
    (DLUD([1, 2, 3], 2), 24),
    (TMD([1, 2, 3], 24), 24),
    (EWIR1([1, 2, 3], 2, 24), 24),
    (EWIR2([1, 2, 3], 2), 24),
]

irrational_target() = [0.4070, 0.3360, 0.2570]

irrational_procedures() = [
    (CRD(irrational_target()), 24),
    (MWUD(irrational_target(), 4), 24),
    (DBCD(irrational_target(), 2), 24),
    (MaxEnt(irrational_target(), 0.5), 24),
    (EWIR2(irrational_target(), 2), 24),
]

all_procedures() =
    vcat(two_arm_equal_procedures(), multi_arm_procedures(), irrational_procedures())
