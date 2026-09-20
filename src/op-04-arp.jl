"""
    ARP

Assessment of the *allocation ratio preserving* (ARP) property of a randomization
procedure.

A procedure is ARP when its *unconditional* allocation probabilities equal the target
allocation proportions at every allocation step, ``\\pi_{jk} = E[\\phi_{jk}] = \\rho_k``.
Departures from ``\\rho_k``, and fluctuations in ``\\pi_{jk}`` as ``j`` increases, indicate
that the procedure lacks the property. `DBCD` and `MaxEnt` are known not to be ARP.

# Fields
- `label`: the simulated procedure.
- `ρ`: target allocation proportions.
- `expected_prb`: the ``n \\times K`` matrix of unconditional allocation probabilities
  ``\\pi_{jk}`` estimated by simulation.
"""
struct ARP
    label::String
    ρ::Vector{Float64}
    expected_prb::Matrix{Float64}
end

function Base.show(io::IO, arp::ARP)
    print(io, "ARP($(arp.label), $(size(arp.expected_prb, 1))×$(size(arp.expected_prb, 2)))")
    return nothing
end

function Base.show(io::IO, mime::MIME"text/plain", arp::ARP)
    ρstr = join([@sprintf("%4.2f", x) for x in arp.ρ], ", ")
    println(io, "Allocation ratio preserving (ARP) property for ", arp.label)
    println(io, "  target allocation proportions: (", ρstr, ")")
    println(io, "  unconditional allocation probabilities:")
    # Write to `io`, not to the default display: the previous implementation used
    # `display`, so the output could not be captured by `sprint`, by a logger, or by
    # Documenter.
    show(io, mime, arp.expected_prb)
    return nothing
end

"""
    max_arp_deviation(arp) -> Float64

The largest absolute deviation ``\\max_{j,k} |\\pi_{jk} - \\rho_k|`` between the
unconditional allocation probabilities and the target proportions --- a single number
summarising how far a procedure departs from the ARP property.
"""
function max_arp_deviation(arp::ARP)
    dev = 0.0
    @inbounds for k in axes(arp.expected_prb, 2), j in axes(arp.expected_prb, 1)
        dev = max(dev, abs(arp.expected_prb[j, k] - arp.ρ[k]))
    end
    return dev
end

"""
    eval_arp(sr)

Evaluate the allocation ratio preserving (ARP) property by estimating the unconditional
allocation probabilities ``\\pi_{jk} = E[\\phi_{jk}]`` from the simulation output.

Returns an [`ARP`](@ref), or a `Vector{ARP}` for a vector of simulated procedures.
"""
function eval_arp(sr::SimulatedRandomization)
    ρ = target_proportions(sr.target)
    expected_prb = dropdims(Statistics.mean(sr.prb; dims = 3); dims = 3)
    return ARP(sr.label, ρ, expected_prb)
end

eval_arp(sr::AbstractVector{<:SimulatedRandomization}) = [eval_arp(item) for item in sr]
