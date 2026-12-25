"""
    MaxEnt(η)
    MaxEnt(w, η)

Maximum Entropy Constrained Balance Randomization (**MaxEnt**), Klotz (1978), extended to
unequal allocation by Ryeznik and Sverdlov (2018).

`MaxEnt(η)` initializes the MaxEnt design with parameter `η ∈ [0, 1]` targeting `1:1`
allocation; `MaxEnt(w, η)` targets the allocation ratio `w`, which may be any positive
(possibly irrational) vector.

The allocation probabilities solve a constrained optimization problem: maximize the entropy
of `P(j)` relative to the target `ρ` subject to a bound on the expected hypothetical
imbalance. The parameter `η` interpolates between the two extremes:

  * `η = 0` is complete randomization (most random, least balanced);
  * `η = 1` is almost deterministic (most balanced, least random) and is used as the
    balance benchmark in [`calc_brt`](@ref).

!!! note
    MaxEnt does not have the allocation ratio preserving (ARP) property; see
    [`eval_arp`](@ref).

# Examples
```jldoctest
julia> MaxEnt([1, 2, 3], 0.5)
MaxEnt(0.5): restricted randomization procedure, targeting 1:2:3 allocation in 3-arm trial.
```
"""
struct MaxEnt{S<:Real,T<:Real} <: RestrictedRandomization
    target::Vector{S}
    parameter::T

    MaxEnt{S,T}(target::Vector{S}, parameter::T) where {S<:Real,T<:Real} = new{S,T}(target, parameter)
end

function MaxEnt(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "MaxEnt")
    _check_in(parameter, 0, 1, "η", "MaxEnt")
    w = simplify(target)
    return MaxEnt{eltype(w),typeof(parameter)}(w, parameter)
end
MaxEnt(parameter::Real) = MaxEnt([1, 1], parameter)

"""
    _bracketed_root(f, lo, hi; atol, maxiter)

Find a zero of a continuous, monotonically increasing `f` known to change sign on
`[lo, hi]`, using the Illinois variant of regula falsi. The bracket is never lost, so the
method cannot diverge --- unlike an open (derivative-free) search started at a single
point, which is what the previous implementation used.
"""
function _bracketed_root(f, lo::Float64, hi::Float64; atol::Float64 = 1e-12, maxiter::Int = 100)
    flo = f(lo)
    flo == 0 && return lo
    fhi = f(hi)
    fhi == 0 && return hi

    m = lo
    for _ in 1:maxiter
        m = (flo * hi - fhi * lo) / (flo - fhi)
        fm = f(m)
        if abs(fm) < atol || (hi - lo) < atol * max(1.0, abs(m))
            return m
        end
        if signbit(fm) == signbit(flo)
            lo, flo = m, fm
            fhi *= 0.5
        else
            hi, fhi = m, fm
            flo *= 0.5
        end
    end
    return m
end

"""
    allocation_prb(rnd::MaxEnt, N)

Allocation probabilities for MaxEnt, given the vector `N` of current treatment numbers.

The implementation follows the closed-form solution of the constrained optimization problem
(Ryeznik and Sverdlov, 2018, Lemma): the degenerate cases `η = 0`, `η = 1` and
`B₁ = ⋯ = B_K` are handled analytically, and only the genuinely interior case
`0 < η < 1` requires a root to be found. The exponentials are evaluated on imbalances
shifted by `min(B)`, which leaves the normalized probabilities unchanged but prevents the
underflow that produced `NaN` probabilities near `η = 1`.
"""
function allocation_prb(rnd::MaxEnt, N::AbstractVector{<:Integer})
    w = rnd.target
    η = Float64(rnd.parameter)
    ρ = target_proportions(w)
    K = length(w)
    j = sum(N) + 1

    # Step 1 of the rule: the hypothetical imbalances that would result from assigning the
    # current subject to each of the K arms in turn. Computed without mutating `N`, so the
    # function is re-entrant and safe to call from multiple threads.
    B = Vector{Float64}(undef, K)
    @inbounds for k in 1:K
        bmax = 0.0
        for i in 1:K
            nik = N[i] + (i == k ? 1 : 0)
            bmax = max(bmax, abs(nik / j - ρ[i]))
        end
        B[k] = bmax
    end

    Bmin = minimum(B)
    Bmax = maximum(B)

    # η = 0, or all hypothetical imbalances equal: P = ρ.
    if η == 0 || (Bmax - Bmin) <= 1e-12
        return ρ
    end

    # η = 1: deterministic on the arm(s) attaining the minimum imbalance, with ties broken
    # in proportion to the target allocation.
    if η == 1
        p = [B[k] <= Bmin + 1e-12 ? ρ[k] : 0.0 for k in 1:K]
        return p ./ sum(p)
    end

    # 0 < η < 1: P_k ∝ ρ_k exp(-μ B_k), with μ the unique root of C(η) - Σ B_k P_k = 0.
    C = η * Bmin + (1 - η) * sum(ρ[k] * B[k] for k in 1:K)
    Bs = B .- Bmin                      # shifted exponents; normalization is unaffected

    weights = similar(ρ)
    function constraint(μ::Float64)
        s = 0.0
        sb = 0.0
        @inbounds for k in 1:K
            e = ρ[k] * exp(-μ * Bs[k])
            weights[k] = e
            s += e
            sb += B[k] * e
        end
        return C - sb / s
    end

    # f(0) < 0 and f(μ) → C - Bmin > 0, so a bracket always exists; find it by doubling.
    hi = 1.0
    while constraint(hi) < 0 && hi < 1e12
        hi *= 2
    end
    μ = _bracketed_root(constraint, 0.0, hi)

    constraint(μ)                       # refresh `weights` at the solution
    return weights ./ sum(weights)
end
