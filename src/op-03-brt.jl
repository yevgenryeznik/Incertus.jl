"""
    BRTReference

Reference curves used to normalize the balance–randomness trade-off for trials that are
not two-arm with equal allocation.

The trade-off is measured against two benchmark designs: `CRD` (most random, least
balanced) and `MaxEnt(1)` (most balanced, least random). Holding them in an explicit object
means they are simulated once and reused, instead of being re-simulated inside every call.
"""
struct BRTReference
    loss_crd::Vector{Float64}
    fi_crd::Vector{Float64}
    loss_maxent::Vector{Float64}
    fi_maxent::Vector{Float64}
end

"""
    brt_reference(target, nsbj, nsim; seed = 314159, kwargs...)

Simulate the `CRD` and `MaxEnt(1)` benchmark designs used to normalize the
balance–randomness trade-off. Pass the result to [`calc_brt`](@ref) to avoid repeating
these simulations.
"""
function brt_reference(
    target::AbstractVector{<:Real},
    nsbj::Integer,
    nsim::Integer;
    seed::Integer = 314159,
    kwargs...,
)
    crd = simulate(CRD(target), nsbj, nsim, seed; kwargs...)
    maxent = simulate(MaxEnt(target, 1), nsbj, nsim, seed; kwargs...)
    return BRTReference(
        calc_cummean_loss(crd),
        calc_fi(crd),
        calc_cummean_loss(maxent),
        calc_fi(maxent),
    )
end

# Benchmarks are recognized by type, not by comparing formatted labels: `MaxEnt(w, 1.0)`
# labels as "MaxEnt(1)" only by accident of formatting, and a user procedure could in
# principle carry a colliding label.
_is_crd(sr::SimulatedRandomization) = sr.rnd isa CRD
_is_maxent_one(sr::SimulatedRandomization) = sr.rnd isa MaxEnt && sr.rnd.parameter == 1

"""
    _normalize(value, lo, hi) -> Vector{Float64}

Map `value` onto the 0–1 scale defined by the benchmark curves `lo` and `hi`, guarding the
first allocation step where all designs coincide and the denominator vanishes.
"""
function _normalize(
    value::AbstractVector{<:Real},
    lo::AbstractVector{<:Real},
    hi::AbstractVector{<:Real},
)
    out = Vector{Float64}(undef, length(value))
    @inbounds for j in eachindex(value)
        denom = hi[j] - lo[j]
        out[j] = abs(denom) < 1e-12 ? 0.0 : (value[j] - lo[j]) / denom
    end
    return out
end

"""
    calc_brt(sr; reference = nothing, nsim = nsimulations(sr), seed = 314159)

Balance–randomness trade-off versus allocation step: the Euclidean distance to the origin
in the (loss, forcing index) plane,

```math
G(j) = \\sqrt{U_B(j)^2 + U_R(j)^2},
```

with smaller values indicating a better trade-off.

For a two-arm trial with equal allocation the loss and forcing index are already on a
common scale and are used directly. Otherwise both are normalized against the `CRD` and
`MaxEnt(1)` benchmarks, which must be simulated; pass a [`brt_reference`](@ref) via
`reference` to reuse them across calls.

!!! note
    `G(1)` is defined to be 0: at the first allocation step every design has identical loss
    and forcing index, so the normalization is degenerate there. The previous
    implementation returned `NaN`.
"""
function calc_brt(
    sr::SimulatedRandomization;
    reference::Union{Nothing,BRTReference} = nothing,
    nsim::Integer = nsimulations(sr),
    seed::Integer = 314159,
    showprogress::Bool = false,
)
    loss = calc_cummean_loss(sr)
    fi = calc_fi(sr)

    if _is_two_arm_equal(sr.target)
        return [sqrt(l^2 + f^2) for (l, f) in zip(loss, fi)]
    end

    ref = if reference !== nothing
        reference
    else
        @info "simulating CRD and MaxEnt(1) benchmarks for the balance-randomness trade-off"
        brt_reference(sr.target, nsubjects(sr), nsim; seed, showprogress)
    end

    loss_crd = _is_crd(sr) ? loss : ref.loss_crd
    fi_crd = _is_crd(sr) ? fi : ref.fi_crd
    loss_maxent = _is_maxent_one(sr) ? loss : ref.loss_maxent
    fi_maxent = _is_maxent_one(sr) ? fi : ref.fi_maxent

    UB = _normalize(loss, loss_maxent, loss_crd)
    UR = _normalize(fi, fi_crd, fi_maxent)
    return [sqrt(b^2 + r^2) for (b, r) in zip(UB, UR)]
end

function calc_brt(
    sr::AbstractVector{<:SimulatedRandomization};
    reference::Union{Nothing,BRTReference} = nothing,
    seed::Integer = 314159,
    showprogress::Bool = false,
)
    isempty(sr) && _argerr("at least one simulated procedure is required.")
    target = first(sr).target

    if _is_two_arm_equal(target)
        return _oc(
            "balance-randomness trade-off",
            "allocation step",
            _combine(calc_brt, sr),
            _labels(sr),
        )
    end

    # Reuse benchmarks already present among the simulated procedures before simulating
    # new ones.
    ref = reference
    if ref === nothing
        crd_idx = findfirst(_is_crd, sr)
        maxent_idx = findfirst(_is_maxent_one, sr)
        if crd_idx !== nothing && maxent_idx !== nothing
            ref = BRTReference(
                calc_cummean_loss(sr[crd_idx]),
                calc_fi(sr[crd_idx]),
                calc_cummean_loss(sr[maxent_idx]),
                calc_fi(sr[maxent_idx]),
            )
        else
            @info "simulating CRD and MaxEnt(1) benchmarks for the balance-randomness trade-off"
            ref = brt_reference(
                target,
                nsubjects(first(sr)),
                nsimulations(first(sr));
                seed,
                showprogress,
            )
        end
    end

    values = _combine(item -> calc_brt(item; reference = ref), sr)
    return _oc("balance-randomness trade-off", "allocation step", values, _labels(sr))
end
