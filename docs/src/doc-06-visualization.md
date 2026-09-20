# Visualizing operating characteristics

`Incertus.jl` does not define its own `plot`, `heatmap` or `violin` functions. Those names
belong to `Plots` and `StatsPlots`, and a package that exports its own would clash with
them: `using Incertus, Plots` would leave every unqualified `plot` call ambiguous.

Instead the package defines plot **recipes**. Load `Plots` yourself and the package's types
will plot directly.

## Operating characteristics

Any [`OperatingCharacteristic`](@ref) — the value returned by `calc_fi`, `calc_cummean_loss`
and the rest when given a vector of simulated procedures — plots as one series per
procedure:

```julia
using Plots, Incertus

sr = simulate([CRD(), PBD(1), BSD(3), EBCD(2//3)], 40, 10_000)

plot(calc_fi(sr))
plot(calc_cummean_loss(sr); ylabel = "cumulative average loss")
```

Axis labels default to the name of the characteristic; any keyword accepted by `Plots.plot`
can be passed to override them.

```@docs
OperatingCharacteristic
```

## The ARP property

An [`ARP`](@ref) object plots the unconditional allocation probabilities against the
allocation step, with the target proportions drawn as dashed reference lines:

```julia
arp = eval_arp(sr)
plot(arp[1])

# several procedures side by side
plot([plot(a) for a in arp]...; layout = (2, 2), size = (1200, 800))
```

## Series types that need reshaped data

Violin and heatmap series take their data in a different shape. Two helpers provide it.

```@docs
long
```

```@docs
as_matrix
```

```julia
using StatsPlots

# distribution of the final imbalance
violin(long(calc_final_imb(sr))...; ylabel = "final imbalance", xrotation = 45)

# balance-randomness trade-off as a heatmap
labels, M = as_matrix(calc_brt(sr))
heatmap(M; yticks = (1:length(labels), labels), xlabel = "allocation step")
```
