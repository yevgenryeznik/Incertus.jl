#####
##### Guessing strategies
#####
#
# The guessing strategies break ties at random, so they consume randomness. They therefore
# take an explicit `rng`: with the previous implementation, which drew from the global
# generator, calling `calc_cummean_epcg` twice on the *same* simulation output returned
# two different answers.

"""
    _pcg_convergence(sr, rng) -> Matrix{Float64}

Indicator matrix of correct guesses under the convergence guessing strategy (two-arm equal
allocation) or the minimum-imbalance guessing strategy (general case).
"""
function _pcg_convergence(sr::SimulatedRandomization, rng::Random.AbstractRNG)
    n, K, S = size(sr.trt)
    trt = sr.trt
    ρ = target_proportions(sr.target)
    two_arm = _is_two_arm_equal(sr.target)

    out = Matrix{Float64}(undef, n, S)
    N = Vector{Int}(undef, K)
    Δ = Vector{Float64}(undef, K)
    cand = Vector{Int}(undef, K)

    @inbounds for s in 1:S
        fill!(N, 0)
        for j in 1:n
            assigned = 1
            for k in 1:K
                if trt[j, k, s] == 1
                    assigned = k
                    break
                end
            end

            guess = if two_arm
                d = N[1] - N[2]
                d == 0 ? (rand(rng) < 0.5 ? 1 : 2) : (d < 0 ? 1 : 2)
            elseif j == 1
                rand(rng, 1:K)          # nothing observed yet: all arms tie
            else
                mn = Inf
                for k in 1:K
                    Δ[k] = N[k] / (j - 1) - ρ[k]
                    mn = min(mn, Δ[k])
                end
                ncand = 0
                for k in 1:K
                    if Δ[k] <= mn + 1e-12
                        ncand += 1
                        cand[ncand] = k
                    end
                end
                ncand == 1 ? cand[1] : cand[rand(rng, 1:ncand)]
            end

            out[j, s] = guess == assigned ? 1.0 : 0.0
            N[assigned] += 1
        end
    end
    return out
end

"""
    _pcg_maxprob(sr, rng) -> Matrix{Float64}

Indicator matrix of correct guesses under the maximum probability guessing strategy: guess
the arm carrying the largest conditional allocation probability, breaking ties at random.
"""
function _pcg_maxprob(sr::SimulatedRandomization, rng::Random.AbstractRNG)
    n, K, S = size(sr.trt)
    trt = sr.trt
    prb = sr.prb

    out = Matrix{Float64}(undef, n, S)
    cand = Vector{Int}(undef, K)

    @inbounds for s in 1:S
        for j in 1:n
            assigned = 1
            for k in 1:K
                if trt[j, k, s] == 1
                    assigned = k
                    break
                end
            end

            mx = -Inf
            for k in 1:K
                mx = max(mx, prb[j, k, s])
            end
            ncand = 0
            for k in 1:K
                if prb[j, k, s] >= mx - 1e-12
                    ncand += 1
                    cand[ncand] = k
                end
            end
            guess = ncand == 1 ? cand[1] : cand[rand(rng, 1:ncand)]

            out[j, s] = guess == assigned ? 1.0 : 0.0
        end
    end
    return out
end

"""
    calc_cummean_epcg(sr, gs; seed = 314159)

Cumulative average of the expected proportion of correct guesses versus allocation step.

# Arguments
- `gs`: the guessing strategy, `"C"` (convergence / minimum imbalance) or `"MP"`
  (maximum probability).

# Keywords
- `seed`: seeds the tie-breaking draws, making the result reproducible.
"""
function calc_cummean_epcg(
    sr::SimulatedRandomization,
    gs::AbstractString;
    seed::Integer = 314159,
)
    if !(gs in ("C", "MP"))
        _argerr("`gs` must be either \"C\" or \"MP\"; got \"$gs\".")
    end
    rng = Random.Xoshiro(seed)
    pcg = gs == "C" ? _pcg_convergence(sr, rng) : _pcg_maxprob(sr, rng)
    return _cummean(vec(Statistics.mean(pcg; dims = 2)))
end

function calc_cummean_epcg(
    sr::AbstractVector{<:SimulatedRandomization},
    gs::AbstractString;
    kwargs...,
)
    name =
        gs == "C" ? "expected proportion of correct guesses (convergence)" :
        "expected proportion of correct guesses (maximum probability)"
    return _oc(
        name,
        "allocation step",
        _combine(item -> calc_cummean_epcg(item, gs; kwargs...), sr),
        _labels(sr),
    )
end

"""
    calc_cummean_pda(sr)

Cumulative average of the proportion of *deterministic assignments* versus allocation step:
the proportion of steps at which some arm is assigned with probability one.

A single tolerance is used for all trial sizes. The previous implementation tested exact
floating-point equality in the two-arm branch and an approximate equality in the general
branch, which under-counted deterministic assignments for procedures whose probabilities
are computed in floating point (`MaxEnt`, `DBCD`, `MWUD`).
"""
function calc_cummean_pda(sr::SimulatedRandomization)
    n, K, S = size(sr.prb)
    prb = sr.prb
    da = Matrix{Float64}(undef, n, S)

    @inbounds for s in 1:S
        for j in 1:n
            deterministic = false
            for k in 1:K
                if prb[j, k, s] >= 1 - 1e-10
                    deterministic = true
                    break
                end
            end
            da[j, s] = deterministic ? 1.0 : 0.0
        end
    end
    return _cummean(vec(Statistics.mean(da; dims = 2)))
end

calc_cummean_pda(sr::AbstractVector{<:SimulatedRandomization}) = _oc(
    "proportion of deterministic assignments",
    "allocation step",
    _combine(calc_cummean_pda, sr),
    _labels(sr),
)

"""
    calc_fi(sr)

Forcing index versus allocation step.

For a two-arm trial with equal allocation,

```math
FI(j) = \\frac{4}{j}\\sum_{i=1}^{j} E\\left|\\phi_i - 0.5\\right|,
```

normalized so that ``FI(j) \\equiv 0`` for CRD and ``FI(j) = 1`` for permuted blocks of
size two at even ``j``. In the general case it is the cumulative average of the expected
Euclidean distance between the vector of allocation probabilities and the target
proportions.

!!! note
    The factor of 4 is required by the stated normalization but is absent from the formula
    printed in the accompanying preprint (arXiv:2407.14248, §2.1.2). The implementation
    here is the normalized quantity.

!!! warning "Scale"
    Only the two-arm equal-allocation form is normalized to `[0, 1]`. The general form
    (preprint eq. 11) is an unnormalized expected distance, so forcing indices are
    comparable across procedures for a given trial but not across the two cases. This is
    why [`calc_brt`](@ref) rescales it against the `MaxEnt(1)` benchmark.
"""
function calc_fi(sr::SimulatedRandomization)
    n, K, S = size(sr.prb)
    prb = sr.prb

    if _is_two_arm_equal(sr.target)
        step = Vector{Float64}(undef, n)
        @inbounds for j in 1:n
            acc = 0.0
            for s in 1:S
                acc += abs(prb[j, 1, s] - 0.5)
            end
            step[j] = acc / S
        end
        return 4 .* _cummean(step)
    else
        ρ = target_proportions(sr.target)
        step = Vector{Float64}(undef, n)
        @inbounds for j in 1:n
            acc = 0.0
            for s in 1:S
                d = 0.0
                for k in 1:K
                    δ = prb[j, k, s] - ρ[k]
                    d += δ * δ
                end
                acc += sqrt(d)
            end
            step[j] = acc / S
        end
        return _cummean(step)
    end
end

calc_fi(sr::AbstractVector{<:SimulatedRandomization}) =
    _oc("forcing index", "allocation step", _combine(calc_fi, sr), _labels(sr))
