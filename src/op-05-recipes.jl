#####
##### Plot recipes
#####
#
# `Incertus` deliberately does not define functions named `plot`, `heatmap` or `violin`.
# Those names are exported by `Plots`/`StatsPlots`; defining and exporting its own meant
# that `using Incertus, Plots` produced an export conflict and every unqualified `plot`
# call in the user's session became an error.
#
# Instead the package defines plot *recipes* through `RecipesBase`, a dependency-free
# package. `plot(oc)` and `plot(arp)` then work with the user's own `Plots`, with no name
# collision and no dependency on the plotting stack.

"""
    long(oc::OperatingCharacteristic) -> (groups, values)

Return an operating characteristic in long format: a vector of procedure labels and the
matching vector of values.

Useful for the `StatsPlots` series types that take grouped data, e.g. a violin plot of the
distribution of the final imbalance:

```julia-repl
julia> using StatsPlots

julia> violin(long(calc_final_imb(sr))...; ylabel = "final imbalance")
```
"""
function long(oc::OperatingCharacteristic)
    df = oc.data
    labels = names(df)
    n = DataFrames.nrow(df)
    groups = Vector{String}(undef, n * length(labels))
    values = Vector{Float64}(undef, n * length(labels))
    idx = 1
    for (i, name) in enumerate(labels)
        col = df[!, i]
        for j in 1:n
            groups[idx] = name
            values[idx] = col[j]
            idx += 1
        end
    end
    return groups, values
end

"""
    as_matrix(oc::OperatingCharacteristic) -> (labels, values)

Return the procedure labels and the `designs × steps` matrix of values.

This is the orientation a heatmap of the balance–randomness trade-off expects:

```julia-repl
julia> using Plots

julia> labels, M = as_matrix(calc_brt(sr));

julia> heatmap(M; yticks = (1:length(labels), labels), xlabel = "allocation step")
```
"""
function as_matrix(oc::OperatingCharacteristic)
    df = oc.data
    labels = names(df)
    values = Matrix{Float64}(undef, length(labels), DataFrames.nrow(df))
    for (i, name) in enumerate(labels)
        values[i, :] = df[!, i]
    end
    return labels, values
end

#####
##### Named plots provided by the package extension
#####
#
# `imbalance_violin` and `brt_heatmap` need data reshaped in a way a recipe cannot express
# on its own, so they are real functions. Their methods live in `ext/IncertusPlotsExt.jl`,
# which Julia loads automatically once `Plots` and `StatsPlots` are available; that keeps
# the plotting stack out of this package's dependencies.

function _plots_fallback(f::Function, name::AbstractString, args)
    if Base.get_extension(@__MODULE__, :IncertusPlotsExt) === nothing
        error(
            "`$name` needs the plotting extension. Run `using Plots, StatsPlots` first " *
            "(they are weak dependencies, so `Incertus` does not install them for you).",
        )
    end
    # The extension is loaded, so this is an ordinary argument-type error.
    throw(MethodError(f, args))
end

"""
    imbalance_violin(oc::OperatingCharacteristic; kwargs...)

Violin plot of a distribution-valued operating characteristic --- in practice the output of
[`calc_final_imb`](@ref), whose rows are simulation runs rather than allocation steps.

Requires `Plots` and `StatsPlots` to be loaded. Any keyword accepted by
`StatsPlots.violin` is forwarded.

```julia
using Plots, StatsPlots, Incertus

sr = simulate([CRD(), PBD(1), BSD(3)], 40, 10_000)
imbalance_violin(calc_final_imb(sr))
```
"""
imbalance_violin(args...; kwargs...) =
    _plots_fallback(imbalance_violin, "imbalance_violin", args)

"""
    brt_heatmap(oc::OperatingCharacteristic; kwargs...)

Heatmap of an operating characteristic across procedures and allocation steps --- in
practice the output of [`calc_brt`](@ref), where the point is to compare the
balance-randomness trade-off of many designs at a glance.

Requires `Plots` to be loaded. Any keyword accepted by `Plots.heatmap` is forwarded.

```julia
using Plots, StatsPlots, Incertus

sr = simulate([CRD(), PBD(1), BSD(3)], 40, 10_000)
brt_heatmap(calc_brt(sr))
```
"""
brt_heatmap(args...; kwargs...) = _plots_fallback(brt_heatmap, "brt_heatmap", args)

RecipesBase.@recipe function f(oc::OperatingCharacteristic)
    df = oc.data
    steps = 1:DataFrames.nrow(df)
    labels = names(df)

    legend --> :outerright
    xguide --> oc.xname
    yguide --> oc.name
    xlims --> (0, length(steps) + 2)

    for (i, name) in enumerate(labels)
        RecipesBase.@series begin
            seriestype --> :path
            label --> name
            steps, df[!, i]
        end
    end
end

RecipesBase.@recipe function f(arp::ARP)
    prb = arp.expected_prb
    n, K = size(prb)
    steps = 1:n

    legend --> :outerright
    xguide --> "allocation step"
    yguide --> "unconditional allocation probability"
    title --> arp.label
    ylims --> (0.0, 1.0)
    xlims --> (0, n + 2)

    for k in 1:K
        RecipesBase.@series begin
            seriestype --> :path
            label --> "pi_$(k)"
            steps, prb[:, k]
        end
    end

    for k in 1:K
        RecipesBase.@series begin
            seriestype --> :hline
            linestyle --> :dash
            linecolor --> :black
            label --> (k == 1 ? "rho_k" : "")
            [arp.ρ[k]]
        end
    end
end
