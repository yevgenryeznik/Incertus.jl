"""
    BUD(λ)
    BUD(w, λ)

Block Urn Design (**BUD**), Zhao and Weng (2011).

`BUD(λ)` initializes the block urn design with parameter `λ > 0` targeting `1:1`
allocation; `BUD(w, λ)` targets the allocation ratio `w`. The design is less predictable
than [`PBD`](@ref) while keeping the imbalance bounded.

# Examples
```jldoctest
julia> BUD([1, 2, 3], 2)
BUD(2): restricted randomization procedure, targeting 1:2:3 allocation in 3-arm trial.
```
"""
struct BUD{T<:Integer} <: RestrictedRandomization
    target::Vector{T}
    parameter::Int

    BUD{T}(target::Vector{T}, parameter::Int) where {T<:Integer} = new{T}(target, parameter)
end

function BUD(target::AbstractVector{<:Real}, parameter::Integer)
    _check_target(target, "BUD"; integer = true)
    _check_positive(parameter, "λ", "BUD")
    w = simplify(target)
    return BUD{eltype(w)}(w, Int(parameter))
end
BUD(parameter::Integer) = BUD([1, 1], parameter)

"""
    allocation_prb(rnd::BUD, N)

Allocation probabilities for BUD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::BUD, N::AbstractVector{<:Integer})
    λ = rnd.parameter
    w = rnd.target
    W = sum(w)
    j = sum(N) + 1

    # number of complete minimal balanced sets among the previous assignments
    k = minimum(fld(N[i], w[i]) for i in eachindex(w))

    denom = W * (λ + k) - (j - 1)
    return [(w[i] * (λ + k) - N[i]) / denom for i in eachindex(w)]
end
