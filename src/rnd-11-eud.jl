"""
    EUD(mti)

Ehrenfest Urn Design (**EUD**), Chen (2000).

`EUD(mti)` initializes the Ehrenfest urn design with maximum tolerated imbalance
`mti > 0`, targeting `1:1` allocation. The allocation probability decreases linearly in the
current imbalance and hits 0 or 1 exactly at the boundary `±mti`.

# Examples
```jldoctest
julia> EUD(3)
EUD(3): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct EUD <: RestrictedRandomization
    target::Vector{Int}
    parameter::Int

    function EUD(target::AbstractVector{<:Real}, parameter::Integer)
        _check_target(target, "EUD"; two_arm = true, equal = true, integer = true)
        _check_positive(parameter, "mti", "EUD")
        return new(simplify(target), Int(parameter))
    end
end
EUD(parameter::Integer) = EUD([1, 1], parameter)

"""
    allocation_prb(rnd::EUD, N)

Allocation probabilities for EUD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::EUD, N::AbstractVector{<:Integer})
    mti = rnd.parameter
    d = N[1] - N[2]
    P = 0.5 * (1 - d / mti)
    return [P, 1 - P]
end
