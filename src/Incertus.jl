"""
    Incertus

Simulation of restricted randomization procedures for two- and multi-arm clinical trials
targeting equal or unequal allocation.

The package generates randomization sequences for a chosen procedure and evaluates its
operating characteristics — balance, randomness, their trade-off, and the allocation ratio
preserving property — by Monte Carlo simulation.

See the [documentation](https://yevgenryeznik.github.io/Incertus.jl/stable/) for a guided
introduction.
"""
module Incertus

import DataFrames
import ProgressMeter
import Random
import RecipesBase
import Statistics

using Printf: @sprintf

# Core types, validation and sampling helpers
include("types.jl")
include("utils.jl")

# Randomization procedures
include("rnd-01-crd.jl")
include("rnd-02-pbd.jl")
include("rnd-03-rand.jl")
include("rnd-04-tbd.jl")
include("rnd-05-ebcd.jl")
include("rnd-06-abcd.jl")
include("rnd-07-gbcd.jl")
include("rnd-08-bsd.jl")
include("rnd-09-bcdwit.jl")
include("rnd-10-bud.jl")
include("rnd-11-eud.jl")
include("rnd-12-bbcd.jl")
include("rnd-13-mwud.jl")
include("rnd-14-dbcd.jl")
include("rnd-15-maxent.jl")
include("rnd-16-dlud.jl")
include("rnd-17-tmd.jl")
include("rnd-18-ewir1.jl")
include("rnd-19-ewir2.jl")

# Simulation engine
include("simulation.jl")

# Operating characteristics
include("op-00-oc.jl")
include("op-01-imb.jl")
include("op-02-rand.jl")
include("op-03-brt.jl")
include("op-04-arp.jl")
include("op-05-recipes.jl")

# Type hierarchy
export Randomization, CompleteRandomization, RestrictedRandomization

# Randomization procedures
export CRD, PBD, RAND, TBD, EBCD, ABCD, GBCD, BSD, BCDWIT
export BUD, EUD, BBCD, MWUD, DBCD, MaxEnt, DLUD, TMD, EWIR1, EWIR2

# Simulation
export SimulatedRandomization, simulate, allocation_prb, label
export assignments, nsubjects, narms, nsimulations

# Operating characteristics
export OperatingCharacteristic
export calc_final_imb, calc_expected_abs_imb, calc_variance_of_imb
export calc_expected_max_abs_imb, calc_cummean_loss
export calc_cummean_epcg, calc_cummean_pda, calc_fi
export calc_brt, BRTReference, brt_reference
export ARP, eval_arp, max_arp_deviation

# Visualization helpers (plotting itself is provided by RecipesBase recipes)
export long, as_matrix, imbalance_violin, brt_heatmap

end # module Incertus
