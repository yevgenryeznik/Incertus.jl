"""
    DBCD(γ)
    DBCD(w, γ)

Doubly-Adaptive Biased Coin Design (**DBCD**), Hu and Zhang (2004).

`DBCD(γ)` initializes the doubly-adaptive biased coin design with parameter `γ > 0`
targeting `1:1` allocation; `DBCD(w, γ)` targets the allocation ratio `w`, which may be any
positive (possibly irrational) vector. Larger `γ` forces the observed allocation closer to
the target.

Until every arm has at least one subject, assignments are made with probabilities equal to
the target proportions.

!!! note
    DBCD does not have the allocation ratio preserving (ARP) property; see
    [`eval_arp`](@ref).

# Examples
```jldoctest
julia> DBCD([1, 2, 3], 2)
DBCD(2): restricted randomization procedure, targeting 1:2:3 allocation in 3-arm trial.
```
"""
struct DBCD{S<:Real,T<:Real} <: RestrictedRandomization
    target::Vector{S}
    parameter::T

    DBCD{S,T}(target::Vector{S}, parameter::T) where {S<:Real,T<:Real} = new{S,T}(target, parameter)
end

function DBCD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "DBCD")
    _check_positive(parameter, "γ", "DBCD")
    w = simplify(target)
    return DBCD{eltype(w),typeof(parameter)}(w, parameter)
end
DBCD(parameter::Real) = DBCD([1, 1], parameter)

"""
    allocation_prb(rnd::DBCD, N)

Allocation probabilities for DBCD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::DBCD, N::AbstractVector{<:Integer})
    γ = rnd.parameter
    ρ = target_proportions(rnd.target)

    if !all(x -> x > 0, N)
        return ρ
    end

    j = sum(N)
    num = [ρ[k] * (ρ[k] / (N[k] / j))^γ for k in eachindex(ρ)]
    return num ./ sum(num)
end
