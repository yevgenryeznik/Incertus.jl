# Changelog

All notable changes to `Incertus.jl` are documented here.

## v0.1.0 — first registered release

The first release in the General registry. The package was previously available only from
GitHub; the changes below are relative to that unreleased code.

### Fixed

- **`RAND` produced invalid allocation probabilities.** The random allocation rule is only
  defined when each arm's target sample size `n·wₖ/sum(w)` is an integer. Without that
  check, roughly a third of simulated `RAND([1, 2], 10)` sequences reached a step with a
  negative probability. The constructor now rejects an incompatible sample size.
- **`TMD` silently missed its target allocation** for the same reason, finishing a
  `TMD([1, 2], 10)` trial at 4:6 rather than the 1:2 target.
- **`MaxEnt` could produce `NaN` probabilities.** At `η = 1` the constraint equation has no
  finite root, and the solver terminated only through underflow of `exp(-μB)`. Since
  `calc_brt` simulates `MaxEnt(1)` as its balance benchmark, this sat on a commonly used
  path. The closed-form solutions for `η = 0` and `η = 1` (Ryeznik and Sverdlov, 2018,
  Lemma) are now used directly, the interior case brackets its root instead of searching
  from a single point, and the exponentials are shifted by `min(B)` for stability.
- **`BSD(0)` was accepted** and assigned every subject to the second arm. `mti` must now be
  positive.
- **`DLUD` threw an `InexactError` for a non-integer immigration parameter**, which the
  constructor nevertheless accepted. The urn composition is now floating point.
- **`MaxEnt` aliased and mutated the caller's treatment-number vector**, making it
  unsafe to call from multiple threads.
- **Simulating a design beyond its own sample size** is now rejected instead of producing
  `NaN` probabilities (`RAND`), an all-zero probability vector (`TMD`) or silently wrong
  sequences (`TBD`).
- **Argument validation used `@assert`**, which is documented as being for internal
  invariants and may be elided by the compiler. All validation now throws `ArgumentError`.
- **Constructor validation was unreachable.** Julia's generated constructors were more
  specific than the validating ones, so invalid arguments were accepted silently. Every
  procedure now defines an inner constructor.
- **`show` methods ignored their `io` argument** and used `display`, so output could not be
  captured by `sprint`, a logger, or Documenter. The two-argument `show` is now the
  compact form and the multi-line form lives in the `MIME"text/plain"` method.
- **`calc_cummean_epcg` was not reproducible**: its tie-breaking guesses were drawn from
  the global RNG, so repeated calls on the same simulation output disagreed.
- **`calc_cummean_pda` under-counted deterministic assignments** for procedures whose
  probabilities are computed in floating point, because the two-arm branch tested exact
  equality while the general branch used a tolerance.
- **`calc_brt` identified its benchmarks by formatted label**, so `MaxEnt(w, 1.0)` was not
  recognized as `MaxEnt(1)` and triggered a redundant simulation. Benchmarks are now
  matched by type and can be supplied explicitly via `brt_reference`.
- **`simplify` was applied inconsistently** across procedures. For `DLUD` this changed
  behaviour: `DLUD([2, 4], a)` started from a different urn composition than
  `DLUD([1, 2], a)` despite representing the same ratio.

### Changed

- **Plotting is provided by `RecipesBase` recipes.** The package no longer defines or
  exports `plot`, `heatmap` or `violin`. Those names belong to `Plots` and `StatsPlots`,
  and exporting its own meant `using Incertus, Plots` produced an export conflict that
  broke every unqualified `plot` call. Use `plot(oc)` with your own `Plots`. The two
  series that need reshaped data are named functions, `imbalance_violin` and
  `brt_heatmap`, supplied by a package extension that loads automatically when `Plots`
  and `StatsPlots` are present; `long` and `as_matrix` expose the reshaped data directly.
  For continuity, `violin(oc)` and `heatmap(oc)` still work while those packages are
  loaded, emitting a deprecation warning and forwarding to the new names; `plot(oc)`,
  `plot(arp)` and `plot(::Vector{ARP})` are unchanged.
- **Operating characteristics return an `OperatingCharacteristic`** rather than a
  `DataFrame`, which is what makes the recipes possible without type piracy. Convert with
  `DataFrame(oc)` or index it directly. `DataFrame` is no longer re-exported.
- **Seeding is per replication.** Each run is driven by its own `Xoshiro`, seeded from a
  master generator. Results no longer depend on the number of threads, and the global RNG
  is never touched. Sequences for a given seed differ from the pre-release code; the
  statistical properties are unchanged.
- **Dependencies reduced** from fifteen to six. `Match`, `Pipe`, `Distributions`,
  `StatsBase`, `Roots`, `Plots`, `StatsPlots`, `ColorSchemes`, `Latexify` and
  `CategoricalArrays` are gone.
- `calc_variance_of_imb` documents that it returns the second moment, which equals the
  variance only when `E[D(j)] = 0`.

### Licence

- **Relicensed from GPL-3.0 to MIT.** The package is intended to be usable as an
  independent validation tool for randomization methods, including inside proprietary
  trial-design tooling at sponsors and CROs; a copyleft licence prevented that. All code in
  the repository was authored by Yevgen Ryeznik, so no third-party consent was required.

### Added

- **Two randomization procedures, `EWIR1` and `EWIR2`** (exponentially weighted imbalance
  randomization), introduced by this package rather than carried over from the preprint.
  They weight the treatments by an exponential penalty
  `exp(-λ·Dₖ)` on the current deviation `Dₖ = Nₖ(j-1) - (j-1)ρₖ`. `EWIR1` weights the
  numbers of subjects still to be allocated and therefore attains the target allocation
  exactly at `n`; `EWIR2` weights the target proportions and needs no sample size. At
  `λ = 0` they reduce exactly to `RAND` and `CRD` respectively, which the tests assert.
  The exponents are shifted before exponentiating, so no choice of `λ` or trial size can
  overflow.
- `assignments(sr; run)` returns a randomization sequence as arm indices, instead of
  requiring the caller to decode the one-hot array by hand.
- `nsubjects`, `narms`, `nsimulations` accessors.
- `brt_reference` and `BRTReference` to compute the balance–randomness benchmarks once and
  reuse them.
- `max_arp_deviation` summarises a procedure's departure from the ARP property.
- `long` and `as_matrix` reshape an operating characteristic for violin and heatmap series.
- Plot recipes draw marker shapes, cycling through ten of them so procedures stay
  distinguishable when curves overlap or the figure is printed in black and white. Markers
  are subsampled to roughly twelve per series and offset between series, because a marker
  at every allocation step merges into a solid band on a trial of any realistic size.
- A test suite: constructor validation, the probability-vector invariant across every
  procedure, the MTI and exact-balance guarantees, the ARP property, metric calibration
  (FI ≡ 0 for CRD, FI = 1 for blocks of two), reproducibility, and `Aqua`.
- CI on Julia 1.10 and current release across Linux, macOS and Windows, plus a threaded
  run; TagBot; CompatHelper; documentation deployment.

### Performance

- Replications run on all available threads.
- Treatment assignments are stored as `Int8`, reducing that array eightfold.
- Running maxima in `calc_expected_max_abs_imb` are computed in one pass rather than
  quadratically.
- `reduce(hcat, ...)` replaces splatting a run-length-sized vector into `hcat`, and the
  abstractly-typed `zeros(Number, ...)` buffer is gone.
- Balance characteristics share a single pass over the simulation output.

A 200-subject, 10,000-run simulation takes about 65 ms on four threads.
