"""
    BBCD(γ)

Bayesian Biased Coin Design (**BBCD**).

`BBCD(γ)` initializes the Bayesian biased coin design with parameter `γ > 0`, targeting
`1:1` allocation.

The first subject is assigned by a fair coin toss and the second is assigned
deterministically to the empty arm; from the third subject onwards both treatment numbers
are strictly positive, which is what makes the ratio `N₂/N₁` in the allocation rule well
defined.

# Examples
```jldoctest
julia> BBCD(0.5)
BBCD(0.5): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct BBCD{T<:Real} <: RestrictedRandomization
    target::Vector{Int}
    parameter::T

    BBCD{T}(target::Vector{Int}, parameter::T) where {T<:Real} = new{T}(target, parameter)
end

function BBCD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "BBCD"; two_arm = true, equal = true, integer = true)
    _check_positive(parameter, "γ", "BBCD")
    w = simplify(target)
    return BBCD{typeof(parameter)}(w, parameter)
end
BBCD(parameter::Real) = BBCD([1, 1], parameter)

"""
    allocation_prb(rnd::BBCD, N)

Allocation probabilities for BBCD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::BBCD, N::AbstractVector{<:Integer})
    γ = rnd.parameter
    j = N[1] + N[2]

    P = if j == 0
        0.5                       # first subject: fair coin
    elseif j == 1
        Float64(N[1] == 0)        # second subject: forced onto the empty arm
    else
        r = N[2] / N[1]
        a = (1 + r / j)^(1 / γ)
        b = (1 + (1 / r) / j)^(1 / γ)
        a / (a + b)
    end
    return [P, 1 - P]
end
