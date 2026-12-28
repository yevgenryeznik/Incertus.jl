# Incertus.jl

> *"The Julia Lego Blocks for Randomized Clinical Trial Designs"*

[![CI](https://github.com/yevgenryeznik/Incertus.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/yevgenryeznik/Incertus.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://yevgenryeznik.github.io/Incertus.jl/stable/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green)](LICENSE)

A Julia package for simulating restricted randomization procedures in **two- and multi-arm
clinical trials** targeting **equal or unequal allocation**. `Incertus.jl` generates
randomization sequences of a given length and evaluates the operating characteristics of a
chosen procedure by Monte Carlo simulation.

## Overview

The choice of a randomization procedure trades off two competing objectives:

- **Balance** — keeping the treatment group sizes close to the target allocation ratio
  throughout the trial;
- **Randomness** — keeping the sequence of assignments unpredictable, guarding against
  selection bias.

`Incertus.jl` provides a simulation-based framework for exploring that trade-off across a
broad catalogue of designs, for any number of arms and any fixed target allocation ratio —
including the irrational-valued proportions that arise from optimal design theory.

### Associated paper

> Ryeznik, Y. and Sverdlov, O. *Incertus.jl — The Julia Lego Blocks for Randomized Clinical
> Trial Designs.* arXiv preprint, 2024. [arXiv:2407.14248](https://arxiv.org/abs/2407.14248)

## Installation

```julia
using Pkg
Pkg.add("Incertus")
```

For the development version, which tracks `main` and may be ahead of the latest release:

```julia
Pkg.add(url = "https://github.com/yevgenryeznik/Incertus.jl")
```

Its documentation is published separately, at
[yevgenryeznik.github.io/Incertus.jl/dev/](https://yevgenryeznik.github.io/Incertus.jl/dev/).

`Incertus.jl` depends only on `DataFrames`, `ProgressMeter` and `RecipesBase` beyond the
standard library, so it loads quickly. Plotting is provided through plot recipes: load
`Plots` yourself when you want to draw something.

## Quick start

A randomization procedure is an object; `simulate` runs it.

```julia
using Incertus

nsbj = 8       # number of subjects
nsim = 1       # number of simulation runs

# a permuted block design with blocks of size 2λ = 4, targeting 1:1 allocation
sr = simulate(PBD(2), nsbj, nsim)

assignments(sr)            # the randomization sequence, as arm indices
sr.prb[:, :, 1]            # the allocation probabilities used at each step
```

Comparing several procedures at once, for a 1:1 trial with 50 subjects:

```julia
using Incertus

nsbj, nsim = 50, 10_000

rnd = [CRD(), PBD(2), RAND(nsbj), BSD(3), EBCD(2//3)]
sr  = simulate(rnd, nsbj, nsim)

fi   = calc_fi(sr)                  # forcing index vs. allocation step
loss = calc_cummean_loss(sr)        # cumulative average loss vs. allocation step
brt  = calc_brt(sr)                 # balance-randomness trade-off
```

A multi-arm trial with unequal allocation — `w` may be integer-valued or any positive
(possibly irrational) vector:

```julia
w = [1, 2, 3]                                    # 1:2:3 allocation in a 3-arm trial
rnd = [CRD(w), PBD(w, 1), BUD(w, 2), MWUD(w, 4), DBCD(w, 2), MaxEnt(w, 0.5)]
sr  = simulate(rnd, 60, 10_000)

eval_arp(sr)                                     # allocation ratio preserving property
```

```julia
ρ = [0.407, 0.336, 0.257]                        # D-optimal allocation proportions
sr = simulate([MWUD(ρ, 10), DBCD(ρ, 2)], 60, 10_000)
```

### Visualization

`Incertus.jl` defines plot *recipes* rather than its own `plot` function, so there is no
name clash with `Plots`:

```julia
using Plots, StatsPlots, Incertus

plot(calc_fi(sr))                                # one series per procedure
plot(eval_arp(sr)[1])                            # unconditional allocation probabilities

imbalance_violin(calc_final_imb(sr))             # distribution of the final imbalance
brt_heatmap(calc_brt(sr))                        # trade-off across designs and steps
```

`imbalance_violin` and `brt_heatmap` are provided by a package extension that loads
automatically once `Plots` and `StatsPlots` are present, so neither is a dependency of
`Incertus.jl`. `long` and `as_matrix` expose the reshaped data if you would rather build
the series yourself.

Series carry marker shapes so designs stay distinguishable where curves overlap, or when a
figure is printed in black and white. Markers are subsampled to about twelve per series —
one per allocation step becomes a solid band on a trial of any realistic size — and pass
`markersize` (a number, or one value per point) to change that.

#### Migrating from the pre-release version

`Incertus.jl` used to export its own `plot`, `violin` and `heatmap`, which is what made
`using Incertus, Plots` ambiguous. Code written against them keeps working once `Plots`
and `StatsPlots` are loaded:

| Pre-release | Now | Status |
|---|---|---|
| `plot(op)` | `plot(op)` | unchanged — handled by a recipe |
| `plot(arp)` for one procedure, or a vector of them | same | unchanged |
| `violin(final_imb)` | `imbalance_violin(final_imb)` | old form works, warns once |
| `heatmap(brt)` | `brt_heatmap(brt)` | old form works, warns once |

The operating-characteristic functions now return an `OperatingCharacteristic` rather than
a `DataFrame`. It indexes the same way (`oc[:, "CRD"]`); call `DataFrame(oc)` when you need
the frame itself.

## Randomization procedures

All procedures are available for two-arm trials; the right-hand column indicates which
also support multi-arm trials and unequal allocation.

| | Procedure | Reference | Target allocation |
|---|---|---|---|
| `CRD` | Completely Randomized Design | — | any |
| `PBD` | Permuted Block Design | — | any integer ratio |
| `RAND` | Random Allocation Rule | Rosenberger & Lachin (2015) | any integer ratio |
| `TBD` | Truncated Binomial Design | Blackwell & Hodges (1957) | 1:1 only |
| `TMD` | Truncated Multinomial Design | Rukhin (2007) | any integer ratio |
| `EBCD` | Efron's Biased Coin Design | Efron (1971) | 1:1 only |
| `ABCD` | **Adjustable** Biased Coin Design | Baldi Antognini & Giovagnoli (2004) | 1:1 only |
| `GBCD` | Generalized Biased Coin Design | Smith (1984) | 1:1 only |
| `BBCD` | Bayesian Biased Coin Design | Ball, Smith & Verdinelli (1993) | 1:1 only |
| `BSD` | Big Stick Design (MTI) | Soares & Wu (1983) | 1:1 only |
| `BCDWIT` | Biased Coin Design With Imbalance Tolerance (MTI) | Chen (1999) | 1:1 only |
| `EUD` | Ehrenfest Urn Design (MTI) | Chen (2000) | 1:1 only |
| `BUD` | Block Urn Design | Zhao & Weng (2011) | any integer ratio |
| `DLUD` | Drop-the-Loser Urn Design | Ivanova (2003) | any integer ratio |
| `MWUD` | Mass Weighted Urn Design | Zhao (2015) | any, incl. irrational |
| `DBCD` | Doubly-Adaptive Biased Coin Design | Hu & Zhang (2004) | any, incl. irrational |
| `MaxEnt` | Maximum Entropy Constrained Balance Randomization | Klotz (1978); Ryeznik & Sverdlov (2018) | any, incl. irrational |
| `EWIR1` | Exponentially Weighted Imbalance Randomization, variant 1 | new in `Incertus.jl` | any integer ratio |
| `EWIR2` | Exponentially Weighted Imbalance Randomization, variant 2 | new in `Incertus.jl` | any, incl. irrational |

*MTI* denotes a design enforcing a **M**aximum **T**olerated **I**mbalance: a hard bound on
how far the running allocation may deviate from the target at any point.

`EWIR1` and `EWIR2` are introduced by this package and are not covered by the preprint
above; the other procedures are those of arXiv:2407.14248.

## Operating characteristics

Each function accepts a single `SimulatedRandomization` (returning a `Vector`) or a vector
of them (returning an `OperatingCharacteristic`, convertible with `DataFrame(oc)`).

### Balance

| Function | Quantity |
|---|---|
| `calc_final_imb` | distribution of the final imbalance across simulation runs |
| `calc_expected_abs_imb` | `E|D(j)|`, or `E[d(j)]` for the multi-arm distance to target |
| `calc_variance_of_imb` | `E[D²(j)]`, the second moment entering the loss |
| `calc_expected_max_abs_imb` | `E{max₁≤ᵢ≤ⱼ |D(i)|}` |
| `calc_cummean_loss` | cumulative average loss `L(j)` (Atkinson, 2002) |

### Randomness

| Function | Quantity |
|---|---|
| `calc_cummean_epcg(sr, "C")` | expected proportion of correct guesses, convergence strategy |
| `calc_cummean_epcg(sr, "MP")` | expected proportion of correct guesses, maximum probability strategy |
| `calc_cummean_pda` | expected proportion of deterministic assignments |
| `calc_fi` | forcing index `FI(j)`, normalized to 0 for CRD and 1 for blocks of 2 |

### Trade-off and the ARP property

| Function | Quantity |
|---|---|
| `calc_brt` | balance–randomness trade-off `G(j)`, the distance to the origin in the (loss, forcing index) plane |
| `brt_reference` | the `CRD` and `MaxEnt(1)` benchmarks used to normalize `G(j)` for multi-arm trials |
| `eval_arp` | unconditional allocation probabilities `πⱼₖ`, for assessing the allocation ratio preserving property |
| `max_arp_deviation` | the largest departure `max |πⱼₖ − ρₖ|` |

## Reproducibility

Every replication is driven by its own generator, seeded from the `seed` argument:

```julia
simulate(rnd, nsbj, nsim, 314159)     # seed is the fourth positional argument
```

Output is bit-for-bit reproducible **regardless of the number of threads** Julia was
started with, and the global random number generator is never touched. Passing the same
seed to different procedures gives them common random numbers, which sharpens comparisons.

Replications run in parallel by default; start Julia with `-t auto` to use it. Pass
`threaded = false` to force serial execution.

## Calling from R

```r
library(JuliaCall)
julia_setup()
julia_library("Incertus")

julia_eval('sr = simulate(PBD([1, 1], 2), 60, 1000);')
julia_eval('assignments(sr)')
```

## Authors

| Name | Affiliation |
|------|-------------|
| [Yevgen Ryeznik](https://github.com/yevgenryeznik) | Department of Mathematics, Uppsala University |
| Oleksandr Sverdlov | Quantitative Sciences, Alnylam Pharmaceuticals |

## License

Released under the [MIT License](LICENSE).

MIT was chosen deliberately: the package is intended to be usable as a validation tool
inside regulated clinical-trial workflows, including proprietary internal tooling, which a
copyleft licence would obstruct.

## Citation

```bibtex
@misc{ryeznik2024incertus,
  author        = {Ryeznik, Yevgen and Sverdlov, Oleksandr},
  title         = {{Incertus.jl} -- The {Julia} {Lego} Blocks for Randomized Clinical Trial Designs},
  year          = {2024},
  eprint        = {2407.14248},
  archivePrefix = {arXiv},
  primaryClass  = {stat.ME},
  url           = {https://arxiv.org/abs/2407.14248}
}
```
