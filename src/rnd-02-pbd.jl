"""
    PBD(λ)
    PBD(w, λ)

Permuted Block Design (**PBD**).

`PBD(λ)` initializes a permuted block design with block size `2λ` targeting `1:1`
allocation. `PBD(w, λ)` targets the allocation ratio `w` with block size `λ*sum(w)`, i.e.
`λ` is the number of minimal balanced sets per block.

# Examples
```jldoctest
julia> PBD(2)
PBD(2): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct PBD{T<:Integer} <: RestrictedRandomization
    target::Vector{T}
    parameter::Int

    PBD{T}(target::Vector{T}, parameter::Int) where {T<:Integer} = new{T}(target, parameter)
end

function PBD(target::AbstractVector{<:Real}, parameter::Integer)
    _check_target(target, "PBD"; integer = true)
    _check_positive(parameter, "λ", "PBD")
    w = simplify(target)
    return PBD{eltype(w)}(w, Int(parameter))
end
PBD(parameter::Integer) = PBD([1, 1], parameter)

"""
    allocation_prb(rnd::PBD, N)

Allocation probabilities for PBD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::PBD, N::AbstractVector{<:Integer})
    w = rnd.target
    λ = rnd.parameter

    bs = λ * sum(w)          # block size
    j = sum(N) + 1           # current allocation step
    k = fld(j - 1, bs)       # number of complete blocks among previous assignments

    denom = bs * (1 + k) - (j - 1)
    return [(λ * w[i] * (1 + k) - N[i]) / denom for i in eachindex(w)]
end
