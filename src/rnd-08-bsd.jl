"""
    BSD(mti)

Big Stick Design (**BSD**), Soares and Wu (1983).

`BSD(mti)` initializes the big stick design with maximum tolerated imbalance `mti > 0`,
targeting `1:1` allocation: assignments are made by fair coin tossing unless the imbalance
has reached `mti`, in which case the under-represented arm is assigned with certainty.

# Examples
```jldoctest
julia> BSD(3)
BSD(3): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct BSD <: RestrictedRandomization
    target::Vector{Int}
    parameter::Int

    function BSD(target::AbstractVector{<:Real}, parameter::Integer)
        _check_target(target, "BSD"; two_arm = true, equal = true, integer = true)
        # `mti` must be strictly positive: with `mti = 0` the design degenerates to
        # assigning every subject to the second arm.
        _check_positive(parameter, "mti", "BSD")
        return new(simplify(target), Int(parameter))
    end
end
BSD(parameter::Integer) = BSD([1, 1], parameter)

"""
    allocation_prb(rnd::BSD, N)

Allocation probabilities for BSD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::BSD, N::AbstractVector{<:Integer})
    mti = rnd.parameter
    d = N[1] - N[2]
    P = abs(d) < mti ? 0.5 : (d == mti ? 0.0 : 1.0)
    return [P, 1 - P]
end
