"""
    EBCD(p)

Efron's Biased Coin Design (**EBCD**), Efron (1971).

`EBCD(p)` initializes Efron's biased coin design with coin bias probability `p ∈ [0.5, 1]`,
targeting `1:1` allocation: the under-represented arm is favoured with probability `p`.
`p = 0.5` reduces to complete randomization. (The preprint states `p ∈ (0.5, 1]`; the
degenerate endpoint is admitted here because it is well defined and useful as a baseline.)

# Examples
```jldoctest
julia> EBCD(2//3)
EBCD(2/3): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct EBCD{T<:Real} <: RestrictedRandomization
    target::Vector{Int}
    parameter::T

    EBCD{T}(target::Vector{Int}, parameter::T) where {T<:Real} = new{T}(target, parameter)
end

function EBCD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "EBCD"; two_arm = true, equal = true, integer = true)
    _check_in(parameter, 0.5, 1, "p", "EBCD")
    w = simplify(target)
    return EBCD{typeof(parameter)}(w, parameter)
end
EBCD(parameter::Real) = EBCD([1, 1], parameter)

"""
    allocation_prb(rnd::EBCD, N)

Allocation probabilities for EBCD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::EBCD, N::AbstractVector{<:Integer})
    p = Float64(rnd.parameter)
    d = N[1] - N[2]
    P = d == 0 ? 0.5 : (d < 0 ? p : 1 - p)
    return [P, 1 - P]
end
