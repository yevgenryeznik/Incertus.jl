"""
    EWIR1(λ, n)
    EWIR1(w, λ, n)

Exponentially Weighted Imbalance Randomization, variant 1 (**EWIR1**).

`EWIR1(λ, n)` initializes the design with parameter `λ ≥ 0` targeting `1:1` allocation in a
trial of sample size `n`; `EWIR1(w, λ, n)` targets the integer allocation ratio `w`.

At the ``j``-th allocation step, write ``D_k = N_k(j-1) - (j-1)\\rho_k`` for the deviation of
the current sample size on arm ``k`` from its target, and
``N_k^{rem} = n\\rho_k - N_k(j-1)`` for the number of subjects still to be allocated to that
arm. The allocation probabilities weight the remaining numbers by an exponential penalty on
the imbalance:

```math
P_k(j) = \\frac{N_k^{rem} e^{-\\lambda D_k}}{\\sum_{i=1}^{K} N_i^{rem} e^{-\\lambda D_i}},
\\quad k = 1, \\ldots, K.
```

`λ = 0` reduces exactly to the random allocation rule [`RAND`](@ref); larger `λ` forces
balance harder and makes the design less random.

Because ``N_k^{rem}`` must stay non-negative, the design is only defined when every arm has
an integer target sample size, so the sample size must be a multiple of `sum(w)`. This is
validated at construction.

!!! note
    The source simulation reports call this procedure `EWD1`.

# Examples
```jldoctest
julia> EWIR1(0.5, 50)
EWIR1(0.5, 50): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.

julia> EWIR1([1, 2, 3, 4], 2, 50)
EWIR1(2, 50): restricted randomization procedure, targeting 1:2:3:4 allocation in 4-arm trial.
```
"""
struct EWIR1{S<:Integer,T<:Real} <: RestrictedRandomization
    target::Vector{S}
    parameter::T
    nsbj::Int

    EWIR1{S,T}(target::Vector{S}, parameter::T, nsbj::Int) where {S<:Integer,T<:Real} =
        new{S,T}(target, parameter, nsbj)
end

function EWIR1(target::AbstractVector{<:Real}, parameter::Real, nsbj::Integer)
    _check_target(target, "EWIR1"; integer = true)
    if parameter < 0
        _argerr("EWIR1: the parameter `λ` must be non-negative; got $parameter.")
    end
    _check_positive(nsbj, "n", "EWIR1")
    w = simplify(target)
    W = sum(w)
    if nsbj % W != 0
        _argerr(
            "EWIR1: the sample size (n = $nsbj) must be a multiple of sum(w) = $W so that " *
            "each arm has an integer target sample size; got n/sum(w) = $(nsbj / W).",
        )
    end
    return EWIR1{eltype(w),typeof(parameter)}(w, parameter, Int(nsbj))
end
EWIR1(parameter::Real, nsbj::Integer) = EWIR1([1, 1], parameter, nsbj)

"""
    allocation_prb(rnd::EWIR1, N)

Allocation probabilities for EWIR1, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::EWIR1, N::AbstractVector{<:Integer})
    w = rnd.target
    λ = rnd.parameter
    nsbj = rnd.nsbj
    W = sum(w)
    K = length(w)

    ρ = target_proportions(w)
    j = sum(N) + 1

    # numbers of subjects still to be allocated to each arm, in exact integer arithmetic:
    # the constructor guarantees that every n*ρₖ is a whole number
    Nrem = [div(nsbj * w[k], W) - N[k] for k in 1:K]

    # deviations of the current sample sizes from the target ones
    D = [N[k] - (j - 1) * ρ[k] for k in 1:K]

    # The exponents are shifted by their maximum before exponentiating. This leaves the
    # normalized probabilities unchanged and makes overflow impossible for any λ, which a
    # direct `exp(-λ*D)` does not: the deviations grow with the trial size.
    #
    # The denominator cannot vanish. The deviations sum to zero, so the largest exponent
    # belongs to an arm with Dₖ ≤ 0, which is therefore not yet full and has Nₖʳᵉᵐ > 0.
    e = [-λ * D[k] for k in 1:K]
    m = maximum(e)
    num = [Nrem[k] * exp(e[k] - m) for k in 1:K]

    return num ./ sum(num)
end

required_nsbj(rnd::EWIR1) = rnd.nsbj
