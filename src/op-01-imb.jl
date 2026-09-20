"""
    calc_final_imb(sr)

Distribution of the *final imbalance* across simulation runs.

Returns a `Vector{Float64}` (one value per run) for a single simulated procedure, or an
[`OperatingCharacteristic`](@ref) whose rows are simulation runs for a vector of them.
"""
function calc_final_imb(sr::SimulatedRandomization)
    imb = _imbalance(sr)
    return Float64[imb[end, s] for s in axes(imb, 2)]
end

calc_final_imb(sr::AbstractVector{<:SimulatedRandomization}) =
    _oc("final imbalance", "simulation run", _combine(calc_final_imb, sr), _labels(sr))

"""
    calc_expected_abs_imb(sr)

Expected absolute imbalance ``E|D(j)|`` (two-arm equal allocation) or expected distance
``E[d(j)]`` (general case) versus allocation step.
"""
function calc_expected_abs_imb(sr::SimulatedRandomization)
    imb = _imbalance(sr)
    return vec(Statistics.mean(abs.(imb); dims = 2))
end

calc_expected_abs_imb(sr::AbstractVector{<:SimulatedRandomization}) = _oc(
    "expected absolute imbalance",
    "allocation step",
    _combine(calc_expected_abs_imb, sr),
    _labels(sr),
)

"""
    calc_variance_of_imb(sr)

Second moment of the imbalance versus allocation step: ``E[D^2(j)]`` for a two-arm trial
with equal allocation, and ``E[d^2(j)] = \\sum_k \\mathrm{var}[N_k(j)]`` in the general
case.

!!! note
    This is the second moment, which coincides with the variance only when
    ``E[D(j)] = 0``. That holds for equal allocation, but not for unequal allocation, nor
    for the non-negative distance ``d(j)``. The name is retained for continuity with the
    published notation; the quantity computed is the one entering the loss ``L(j)``.
"""
function calc_variance_of_imb(sr::SimulatedRandomization)
    imb = _imbalance(sr)
    return vec(Statistics.mean(abs2.(imb); dims = 2))
end

calc_variance_of_imb(sr::AbstractVector{<:SimulatedRandomization}) = _oc(
    "variance of imbalance",
    "allocation step",
    _combine(calc_variance_of_imb, sr),
    _labels(sr),
)

"""
    calc_expected_max_abs_imb(sr)

Expected maximum absolute imbalance over the first ``j`` allocation steps,
``E\\{\\max_{1 \\le i \\le j} |D(i)|\\}``, versus allocation step.
"""
function calc_expected_max_abs_imb(sr::SimulatedRandomization)
    imb = abs.(_imbalance(sr))
    # Running maxima down each column in a single pass: the previous implementation
    # recomputed `maximum(abs_imb[1:j, s])` for every `j`, which is quadratic in `n`.
    running = accumulate(max, imb; dims = 1)
    return vec(Statistics.mean(running; dims = 2))
end

calc_expected_max_abs_imb(sr::AbstractVector{<:SimulatedRandomization}) = _oc(
    "expected maximum absolute imbalance",
    "allocation step",
    _combine(calc_expected_max_abs_imb, sr),
    _labels(sr),
)

"""
    calc_cummean_loss(sr)

Cumulative average loss (Atkinson, 2002) versus allocation step:

```math
L(j) = \\frac{1}{j}\\sum_{i=1}^{j} \\frac{E[D^2(i)]}{i}.
```
"""
function calc_cummean_loss(sr::SimulatedRandomization)
    variance_of_imb = calc_variance_of_imb(sr)
    steps = 1:length(variance_of_imb)
    return _cummean(variance_of_imb ./ steps)
end

calc_cummean_loss(sr::AbstractVector{<:SimulatedRandomization}) = _oc(
    "cumulative average loss",
    "allocation step",
    _combine(calc_cummean_loss, sr),
    _labels(sr),
)
