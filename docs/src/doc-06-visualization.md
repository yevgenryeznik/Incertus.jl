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

## Violin and heatmap

Two series types need their data reshaped, so they are provided as named functions by a
package extension that loads automatically once `Plots` and `StatsPlots` are present.

```@docs
imbalance_violin
```

```@docs
brt_heatmap
```

```julia
using Plots, StatsPlots, Incertus

imbalance_violin(calc_final_imb(sr))
brt_heatmap(calc_brt(sr))
```

If you would rather build the series yourself, these helpers expose the reshaped data.

```@docs
long
```

```@docs
as_matrix
```

```julia
groups, values = long(calc_final_imb(sr))
labels, M = as_matrix(calc_brt(sr))
```
