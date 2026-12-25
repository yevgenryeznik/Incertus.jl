#####
##### Abstract type hierarchy
#####

"""
    Randomization

Abstract supertype of every randomization procedure implemented in `Incertus`.
"""
abstract type Randomization end

"""
    CompleteRandomization <: Randomization

Supertype of *unrestricted* (complete) randomization procedures, i.e. procedures whose
allocation probabilities do not depend on the past treatment assignments.
"""
abstract type CompleteRandomization <: Randomization end

"""
    RestrictedRandomization <: Randomization

Supertype of *restricted* randomization procedures, i.e. procedures whose allocation
probabilities depend on the current treatment numbers ``N(j-1)``.
"""
abstract type RestrictedRandomization <: Randomization end

#####
##### Argument validation
#####
#
# Validation is performed with `ArgumentError`/`DomainError` rather than `@assert`:
# `@assert` is documented as being reserved for internal invariants and may be elided by
# the compiler, which would silently disable every check below.

_argerr(msg::AbstractString) = throw(ArgumentError(msg))

"""
    _check_target(w, procedure; two_arm=false, equal=false, integer=false)

Validate a target allocation vector `w` for the procedure named `procedure`.
Throws an `ArgumentError` with an actionable message when `w` is not admissible.
"""
function _check_target(
    w::AbstractVector{<:Real},
    procedure::AbstractString;
    two_arm::Bool = false,
    equal::Bool = false,
    integer::Bool = false,
)
    if isempty(w)
        _argerr("$procedure: the target allocation vector must not be empty.")
    end
    if !all(x -> x > 0, w)
        _argerr("$procedure: every target allocation ratio must be positive; got $w.")
    end
    if !all(isfinite, w)
        _argerr("$procedure: the target allocation vector must be finite; got $w.")
    end
    if two_arm && length(w) != 2
        _argerr(
            "$procedure is implemented for two-arm trials only; " *
            "got a target allocation with $(length(w)) arms ($w).",
        )
    end
    if equal && !allequal(w)
        _argerr(
            "$procedure is implemented for equal allocation only; got target allocation $w.",
        )
    end
    if integer && !(eltype(w) <: Integer)
        _argerr(
            "$procedure requires an integer-valued target allocation; " *
            "got an element type of $(eltype(w)).",
        )
    end
    return nothing
end

"""
    _check_positive(value, name, procedure)

Validate that a strictly positive parameter is strictly positive.
"""
function _check_positive(value::Real, name::AbstractString, procedure::AbstractString)
    if !(value > 0)
        _argerr("$procedure: the parameter `$name` must be positive; got $value.")
    end
    return nothing
end

"""
    _check_in(value, lo, hi, name, procedure)

Validate that a parameter lies in the closed interval `[lo, hi]`.
"""
function _check_in(
    value::Real,
    lo::Real,
    hi::Real,
    name::AbstractString,
    procedure::AbstractString,
)
    if !(lo <= value <= hi)
        _argerr("$procedure: the parameter `$name` must lie in [$lo, $hi]; got $value.")
    end
    return nothing
end

#####
##### Target allocation helpers
#####

"""
    simplify(w)

Reduce an integer- or rational-valued target allocation to its smallest equivalent form by
dividing through by the greatest common divisor. Real-valued (possibly irrational) targets
are returned unchanged, as they admit no such reduction.

```jldoctest
julia> Incertus.simplify([2, 4, 6])
3-element Vector{Int64}:
 1
 2
 3
```
"""
function simplify(w::AbstractVector{<:Integer})
    g = reduce(gcd, w)
    return g == 0 ? collect(Int, w) : Int[Int(x ÷ g) for x in w]
end

function simplify(w::AbstractVector{<:Rational})
    g = reduce(gcd, w)
    g == 0 && return collect(w)
    v = w ./ g
    return all(isinteger, v) ? Int[Int(x) for x in v] : collect(w)
end

simplify(w::AbstractVector{<:Real}) = collect(w)

"""
    target_proportions(w) -> Vector{Float64}

Convert a target allocation ratio to target allocation proportions ``\\rho_k = w_k / \\sum_i w_i``.
"""
target_proportions(w::AbstractVector{<:Real}) = Float64.(w) ./ sum(w)

#####
##### Sampling helpers
#####
#
# `Incertus` deliberately does not depend on `Distributions.jl` or `StatsBase.jl` for
# sampling: a categorical draw from an explicit probability vector is a handful of lines,
# and avoiding those dependencies keeps `using Incertus` fast.

"""
    _sample_index(rng, p) -> Int

Draw an index from the categorical distribution given by the probability vector `p`.
`p` is assumed to have already been validated by [`_check_allocation_prb`](@ref).
"""
@inline function _sample_index(rng::Random.AbstractRNG, p::AbstractVector{<:Real})
    u = rand(rng)
    c = 0.0
    @inbounds for k in eachindex(p)
        c += p[k]
        if u <= c
            return k
        end
    end
    # Reached only when the probabilities sum to marginally less than one because of
    # floating-point round-off; fall back to the last admissible index.
    @inbounds for k in reverse(eachindex(p))
        if p[k] > 0
            return k
        end
    end
    return lastindex(p)
end

"""
    _sample_index_weighted(rng, weights, total) -> Int

Draw an index proportionally to unnormalised, non-negative `weights` summing to `total`.
Used by the drop-the-loser urn design, whose state is an urn composition rather than a
probability vector.
"""
@inline function _sample_index_weighted(
    rng::Random.AbstractRNG,
    weights::AbstractVector{<:Real},
    total::Real,
)
    u = rand(rng) * total
    c = 0.0
    @inbounds for k in eachindex(weights)
        c += weights[k]
        if u <= c
            return k
        end
    end
    return lastindex(weights)
end

"""
    _check_allocation_prb(p, rnd, j)

Verify that `p` is a valid probability vector before it is used to make a treatment
assignment, and raise an informative error otherwise.

This guard exists because several procedures are only well defined for particular
combinations of target allocation and sample size (for example, the random allocation rule
requires the sample size to be a multiple of `sum(w)`). Without it, an inadmissible
parameter combination surfaces much later as an opaque sampling error.
"""
function _check_allocation_prb(p::AbstractVector{<:Real}, rnd::Randomization, j::Integer)
    ok = true
    @inbounds for x in p
        if !isfinite(x) || x < -1e-9 || x > 1 + 1e-9
            ok = false
            break
        end
    end
    if ok && !isapprox(sum(p), 1; atol = 1e-8)
        ok = false
    end
    if !ok
        throw(
            ArgumentError(
                "$(label(rnd)) produced an invalid vector of allocation probabilities at " *
                "allocation step $j: $p.\nThis usually means the procedure was given a " *
                "parameter combination it is not defined for (for example, a sample size " *
                "that is not compatible with the target allocation ratio).",
            ),
        )
    end
    return nothing
end
