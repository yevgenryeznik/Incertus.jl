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

"""
Marker shapes cycled across series so that procedures stay distinguishable when the plot
is printed in black and white, or when two designs have similar curves.
"""
const MARKER_SHAPES = [
    :circle,
    :rect,
    :utriangle,
    :diamond,
    :star5,
    :dtriangle,
    :hexagon,
    :cross,
    :star4,
    :pentagon,
]

_marker_shape(i::Integer) = MARKER_SHAPES[mod1(i, length(MARKER_SHAPES))]

const _SUBSCRIPT_DIGITS = ('₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉')

"""
    _subscript(k) -> String

Render a non-negative integer with Unicode subscript digits, so series can be labelled
`π₁`, `π₂`, … without a LaTeX rendering dependency.
"""
_subscript(k::Integer) = join(_SUBSCRIPT_DIGITS[d-'0'+1] for d in string(k))

"""
    _marker_sizes(n, nseries, i; target = 12, markersize = 5)

Per-point marker sizes that draw roughly `target` markers on a series of `n` points,
suppressing the rest by giving them size zero.

Drawing a marker at every allocation step is unreadable once a trial has more than a few
dozen subjects: the markers merge into a band and hide the curve they are meant to
identify. Subsampling keeps the shape legible at any trial size. Successive series are
offset from one another so their markers interleave rather than overlap.

The first point always carries a marker, so the legend entry shows the shape.
"""
function _marker_sizes(
    n::Integer,
    nseries::Integer,
    i::Integer;
    target::Integer = 12,
    markersize::Real = 5,
)
    ms = Float64(markersize)
    n <= target && return fill(ms, n)

    stride = max(1, cld(n, target))
    offset = mod(round(Int, (i - 1) * stride / max(nseries, 1)), stride)
    return [(j == 1 || (j - 1) % stride == offset) ? ms : 0.0 for j in 1:n]
end

RecipesBase.@recipe function f(oc::OperatingCharacteristic)
    df = oc.data
    n = DataFrames.nrow(df)
    steps = 1:n
    labels = names(df)

    legend --> :outerright
    xguide --> oc.xname
    yguide --> oc.name
    xlims --> (0, n + 2)

    for (i, name) in enumerate(labels)
        RecipesBase.@series begin
            seriestype --> :path
            label --> name
            markershape --> _marker_shape(i)
            markersize --> _marker_sizes(n, length(labels), i)
            markerstrokewidth --> 0.5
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
            label --> "π$(_subscript(k))"
            markershape --> _marker_shape(k)
            markersize --> _marker_sizes(n, K, k)
            markerstrokewidth --> 0.5
            steps, prb[:, k]
        end
    end

    for k in 1:K
        RecipesBase.@series begin
            seriestype --> :hline
            linestyle --> :dash
            linecolor --> :black
            label --> (k == 1 ? "ρₖ" : "")
            [arp.ρ[k]]
        end
    end
end
