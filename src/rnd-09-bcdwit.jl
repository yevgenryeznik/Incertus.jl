"""
    BCDWIT(p, mti)

Biased Coin Design With Imbalance Tolerance (**BCDWIT**), Chen (1999).

`BCDWIT(p, mti)` initializes the biased coin design with imbalance tolerance, with coin
bias `p ∈ [0.5, 1]` and maximum tolerated imbalance `mti > 0`, targeting `1:1` allocation.
It behaves as [`EBCD`](@ref) while the imbalance is below `mti` and as [`BSD`](@ref) once
the boundary is reached.

# Examples
```jldoctest
julia> BCDWIT(2//3, 3)
BCDWIT(2/3, 3): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct BCDWIT{T<:Real} <: RestrictedRandomization
    target::Vector{Int}
    parameter1::T
    parameter2::Int

    BCDWIT{T}(target::Vector{Int}, parameter1::T, parameter2::Int) where {T<:Real} = new{T}(target, parameter1, parameter2)
end

function BCDWIT(target::AbstractVector{<:Real}, parameter1::Real, parameter2::Integer)
    _check_target(target, "BCDWIT"; two_arm = true, equal = true, integer = true)
    _check_in(parameter1, 0.5, 1, "p", "BCDWIT")
    _check_positive(parameter2, "mti", "BCDWIT")
    w = simplify(target)
    return BCDWIT{typeof(parameter1)}(w, parameter1, Int(parameter2))
end
BCDWIT(parameter1::Real, parameter2::Integer) = BCDWIT([1, 1], parameter1, parameter2)

"""
    allocation_prb(rnd::BCDWIT, N)

Allocation probabilities for BCDWIT, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::BCDWIT, N::AbstractVector{<:Integer})
    p = Float64(rnd.parameter1)
    mti = rnd.parameter2
    d = N[1] - N[2]
    P = if abs(d) < mti
        d == 0 ? 0.5 : (d < 0 ? p : 1 - p)
    else
        d == mti ? 0.0 : 1.0
    end
    return [P, 1 - P]
end
