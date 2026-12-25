module IncertusPlotsExt

using Incertus
using Plots
using StatsPlots

"""
Build the `designs × values` layout a grouped series needs, using integer x positions so
the procedures appear in the order they were simulated rather than in alphabetical order.
"""
function _grouped(oc::Incertus.OperatingCharacteristic)
    labels, values = Incertus.as_matrix(oc)     # labels × steps
    ndesign, n = size(values)
    x = repeat(1:ndesign; inner = n)
    y = vec(permutedims(values))                # column-major over steps, per design
    return labels, x, y
end

function Incertus.imbalance_violin(oc::Incertus.OperatingCharacteristic; kwargs...)
    labels, x, y = _grouped(oc)
    return StatsPlots.violin(
        x,
        y;
        legend = false,
        ylabel = oc.name,
        xticks = (1:length(labels), labels),
        xrotation = 45,
        size = (1200, 800),
        kwargs...,
    )
end

function Incertus.brt_heatmap(oc::Incertus.OperatingCharacteristic; kwargs...)
    labels, values = Incertus.as_matrix(oc)
    return Plots.heatmap(
        values;
        yticks = (1:length(labels), labels),
        xlabel = oc.xname,
        colorbar_title = oc.name,
        size = (1200, 800),
        kwargs...,
    )
end

#####
##### Compatibility with the pre-release API
#####
#
# Before v0.1.0 the package exported its own `plot`, `violin` and `heatmap`, which is what
# made `using Incertus, Plots` ambiguous. Those exports are gone, but code written against
# them still works once `Plots` and `StatsPlots` are loaded, because the methods below
# attach to the *user's* `violin` and `heatmap` for `Incertus`'s own types. That is an
# ordinary method extension, not type piracy: the argument type belongs to `Incertus`.
#
# `plot(oc)` and `plot(arp)` need no shim — the recipes already cover them.

function StatsPlots.violin(oc::Incertus.OperatingCharacteristic; kwargs...)
    @warn(
        "`violin(oc)` is deprecated and will be removed in a future release; " *
        "use `imbalance_violin(oc)` instead.",
        maxlog = 1
    )
    return Incertus.imbalance_violin(oc; kwargs...)
end

function Plots.heatmap(oc::Incertus.OperatingCharacteristic; kwargs...)
    @warn(
        "`heatmap(oc)` is deprecated and will be removed in a future release; " *
        "use `brt_heatmap(oc)` instead.",
        maxlog = 1
    )
    return Incertus.brt_heatmap(oc; kwargs...)
end

"""
    plot(arps::AbstractVector{ARP}; kwargs...)

Lay out the ARP plots of several procedures on one figure, in a grid close to square.

This is not deprecated: the pre-release `plot(::Vector{ARP})` is carried over, since
plotting one procedure per panel is how the ARP property is usually inspected.
"""
function Plots.plot(arps::AbstractVector{Incertus.ARP}; kwargs...)
    isempty(arps) && throw(ArgumentError("no ARP results to plot."))
    n = length(arps)
    ncols = ceil(Int, sqrt(n))
    nrows = ceil(Int, n / ncols)

    # Every panel carries the same series, so only the first one needs a legend; repeating
    # it wastes width and lets one panel's legend collide with the next panel's axis label.
    panels = [
        Plots.plot(
            a;
            legend = (i == 1 ? :outerright : false),
            titlefontsize = 11,
            legendfontsize = 8,
            guidefontsize = 9,
            tickfontsize = 8,
        ) for (i, a) in enumerate(arps)
    ]

    return Plots.plot(
        panels...;
        layout = (nrows, ncols),
        size = (620 * ncols, 460 * nrows),
        left_margin = 8Plots.mm,
        bottom_margin = 8Plots.mm,
        top_margin = 4Plots.mm,
        right_margin = 4Plots.mm,
        kwargs...,
    )
end

end # module IncertusPlotsExt
