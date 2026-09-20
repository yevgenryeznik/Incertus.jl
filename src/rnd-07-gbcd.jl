"""
    GBCD(γ)

Generalized Biased Coin Design (**GBCD**), Smith (1984).

`GBCD(γ)` initializes the generalized biased coin design with parameter `γ ≥ 0`, targeting
`1:1` allocation. Larger `γ` yields a more balanced, less random procedure; `γ = 0`
reduces to complete randomization.

# Examples
```jldoctest
julia> GBCD(2)
GBCD(2): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct GBCD{T<:Real} <: RestrictedRandomization
    target::Vector{Int}
    parameter::T

    GBCD{T}(target::Vector{Int}, parameter::T) where {T<:Real} = new{T}(target, parameter)
end

function GBCD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "GBCD"; two_arm = true, equal = true, integer = true)
    if parameter < 0
        _argerr("GBCD: the parameter `γ` must be non-negative; got $parameter.")
    end
    w = simplify(target)
    return GBCD{typeof(parameter)}(w, parameter)
end
GBCD(parameter::Real) = GBCD([1, 1], parameter)

"""
    allocation_prb(rnd::GBCD, N)

Allocation probabilities for GBCD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::GBCD, N::AbstractVector{<:Integer})
    γ = rnd.parameter
    j = sum(N) + 1
    P = j == 1 ? 0.5 : N[2]^γ / (N[1]^γ + N[2]^γ)
    return [P, 1 - P]
end
