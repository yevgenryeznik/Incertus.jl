"""
    ABCD(a)

Adjustable Biased Coin Design (**ABCD**), Baldi Antognini and Giovagnoli (2004).

`ABCD(a)` initializes the adjustable biased coin design with parameter `a ≥ 0`, targeting
`1:1` allocation. The allocation function is ``F_a(x) = (|x|^a + 1)^{-1}``; larger `a`
forces balance more aggressively, and `a = 0` reduces to complete randomization.

!!! note
    This is the *adjustable* biased coin design of Baldi Antognini and Giovagnoli, not
    Wei's (1977) adaptive biased coin design.

# Examples
```jldoctest
julia> ABCD(2)
ABCD(2): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct ABCD{T<:Real} <: RestrictedRandomization
    target::Vector{Int}
    parameter::T

    ABCD{T}(target::Vector{Int}, parameter::T) where {T<:Real} = new{T}(target, parameter)
end

function ABCD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "ABCD"; two_arm = true, equal = true, integer = true)
    if parameter < 0
        _argerr("ABCD: the parameter `a` must be non-negative; got $parameter.")
    end
    w = simplify(target)
    return ABCD{typeof(parameter)}(w, parameter)
end
ABCD(parameter::Real) = ABCD([1, 1], parameter)

"""
    allocation_prb(rnd::ABCD, N)

Allocation probabilities for ABCD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::ABCD, N::AbstractVector{<:Integer})
    a = rnd.parameter
    d = N[1] - N[2]
    p = abs(d)^a / (abs(d)^a + 1)
    P = abs(d) <= 1 ? 0.5 : (d < -1 ? p : 1 - p)
    return [P, 1 - P]
end
