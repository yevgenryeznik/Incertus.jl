# Simulation

`simulate` is the core function of the package: it generates treatment assignments and the
conditional allocation probabilities that produced them.

```@docs
simulate
```

```@docs
SimulatedRandomization
```

## Working with the output

```@docs
assignments
```

```@docs
nsubjects
```

```@docs
narms
```

```@docs
nsimulations
```

## Reproducibility and parallelism

Each replication is driven by its own random number generator, seeded from a master
generator built from `seed`. Two consequences follow:

- output is bit-for-bit reproducible **regardless of how many threads** Julia was started
  with, so `julia -t auto` costs nothing in reproducibility;
- the same `seed` given to different procedures gives them *common random numbers*, which
  reduces the variance of comparisons between designs.

`simulate` never touches Julia's global random number generator.

```@repl
using Incertus
sr1 = simulate(PBD(2), 8, 100, 2024; showprogress = false);
sr2 = simulate(PBD(2), 8, 100, 2024; showprogress = false);
sr1.trt == sr2.trt
assignments(sr1)
```
