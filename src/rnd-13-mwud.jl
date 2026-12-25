"""
    MWUD(α)
    MWUD(w, α)

Mass Weighted Urn Design (**MWUD**), Zhao (2015).

`MWUD(α)` initializes the mass weighted urn design with parameter `α > 0` targeting `1:1`
allocation; `MWUD(w, α)` targets the allocation ratio `w`, which may be any positive
(possibly irrational) vector. Smaller `α` gives tighter balance; larger `α` gives more
randomness.

# Examples
```jldoctest
julia> MWUD([0.4, 0.35, 0.25], 4)
MWUD(4): restricted randomization procedure, targeting 0.4:0.35:0.25 allocation in 3-arm trial.
```
"""
struct MWUD{S<:Real,T<:Real} <: RestrictedRandomization
    target::Vector{S}
    parameter::T

    MWUD{S,T}(target::Vector{S}, parameter::T) where {S<:Real,T<:Real} = new{S,T}(target, parameter)
end

function MWUD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "MWUD")
    _check_positive(parameter, "α", "MWUD")
    w = simplify(target)
    return MWUD{eltype(w),typeof(parameter)}(w, parameter)
end
MWUD(parameter::Real) = MWUD([1, 1], parameter)

"""
    allocation_prb(rnd::MWUD, N)

Allocation probabilities for MWUD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::MWUD, N::AbstractVector{<:Integer})
    α = rnd.parameter
    ρ = target_proportions(rnd.target)
    j = sum(N) + 1

    num = [max(α * ρ[k] - N[k] + (j - 1) * ρ[k], 0.0) for k in eachindex(ρ)]
    return num ./ sum(num)
end
