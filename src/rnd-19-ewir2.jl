"""
    EWIR2(λ)
    EWIR2(w, λ)

Exponentially Weighted Imbalance Randomization, variant 2 (**EWIR2**).

`EWIR2(λ)` initializes the design with parameter `λ ≥ 0` targeting `1:1` allocation;
`EWIR2(w, λ)` targets the allocation ratio `w`, which may be any positive (possibly
irrational) vector.

At the ``j``-th allocation step, write ``D_k = N_k(j-1) - (j-1)\\rho_k`` for the deviation of
the current sample size on arm ``k`` from its target. The allocation probabilities weight
the target proportions by an exponential penalty on the imbalance:

```math
P_k(j) = \\frac{\\rho_k e^{-\\lambda D_k}}{\\sum_{i=1}^{K} \\rho_i e^{-\\lambda D_i}},
\\quad k = 1, \\ldots, K.
```

`λ = 0` reduces exactly to complete randomization [`CRD`](@ref); larger `λ` forces balance
harder and makes the design less random.

Unlike [`EWIR1`](@ref), this design does not refer to the total sample size, so it needs no
`n` and places no divisibility requirement on the target allocation.

!!! note
    The source simulation reports call this procedure `EWD2`, and give its type a sample
    size field. The allocation rule above does not use one, so it is not a parameter here.

# Examples
```jldoctest
julia> EWIR2(0.5)
EWIR2(0.5): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.

julia> EWIR2([1, 2, 3, 4], 2)
EWIR2(2): restricted randomization procedure, targeting 1:2:3:4 allocation in 4-arm trial.
```
"""
struct EWIR2{S<:Real,T<:Real} <: RestrictedRandomization
    target::Vector{S}
    parameter::T

    EWIR2{S,T}(target::Vector{S}, parameter::T) where {S<:Real,T<:Real} =
        new{S,T}(target, parameter)
end

function EWIR2(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "EWIR2")
    if parameter < 0
        _argerr("EWIR2: the parameter `λ` must be non-negative; got $parameter.")
    end
    w = simplify(target)
    return EWIR2{eltype(w),typeof(parameter)}(w, parameter)
end
EWIR2(parameter::Real) = EWIR2([1, 1], parameter)

"""
    allocation_prb(rnd::EWIR2, N)

Allocation probabilities for EWIR2, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::EWIR2, N::AbstractVector{<:Integer})
    w = rnd.target
    λ = rnd.parameter
    K = length(w)

    ρ = target_proportions(w)
    j = sum(N) + 1

    # deviations of the current sample sizes from the target ones
    D = [N[k] - (j - 1) * ρ[k] for k in 1:K]

    # The exponents are shifted by their maximum before exponentiating: the normalized
    # probabilities are unchanged and `exp` cannot overflow for any λ. The arm attaining
    # the maximum contributes ρₖ > 0, so the denominator is bounded away from zero.
    e = [-λ * D[k] for k in 1:K]
    m = maximum(e)
    num = [ρ[k] * exp(e[k] - m) for k in 1:K]

    return num ./ sum(num)
end
