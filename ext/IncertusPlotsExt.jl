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

end # module IncertusPlotsExt
