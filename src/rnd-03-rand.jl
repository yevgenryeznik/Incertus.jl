"""
    RAND(n)
    RAND(w, n)

Random Allocation Rule (**Rand**).

`RAND(n)` initializes a random allocation rule targeting `1:1` allocation in a trial of
sample size `n`; `RAND(w, n)` targets the allocation ratio `w`.

The design allocates exactly `n * wₖ / sum(w)` subjects to arm `k`, so the sample size must
be a multiple of `sum(w)`. This is validated at construction: without the check, the
procedure silently produces negative allocation probabilities partway through the trial.

# Examples
```jldoctest
julia> RAND([1, 2], 12)
RAND(12): restricted randomization procedure, targeting 1:2 allocation in 2-arm trial.
```
"""
struct RAND{T<:Integer} <: RestrictedRandomization
    target::Vector{T}
    parameter::Int

    RAND{T}(target::Vector{T}, parameter::Int) where {T<:Integer} = new{T}(target, parameter)
end

function RAND(target::AbstractVector{<:Real}, parameter::Integer)
    _check_target(target, "RAND"; integer = true)
    _check_positive(parameter, "n", "RAND")
    w = simplify(target)
    W = sum(w)
    if parameter % W != 0
        _argerr(
            "RAND: the sample size (n = $parameter) must be a multiple of sum(w) = $W so " *
            "that each arm has an integer target sample size; got n/sum(w) = " *
            "$(parameter / W).",
        )
    end
    return RAND{eltype(w)}(w, Int(parameter))
end
RAND(parameter::Integer) = RAND([1, 1], parameter)

"""
    allocation_prb(rnd::RAND, N)

Allocation probabilities for the random allocation rule, given the vector `N` of current
treatment numbers.
"""
function allocation_prb(rnd::RAND, N::AbstractVector{<:Integer})
    w = rnd.target
    nsbj = rnd.parameter
    W = sum(w)
    j = sum(N) + 1

    denom = nsbj - (j - 1)
    return [(w[i] / W * nsbj - N[i]) / denom for i in eachindex(w)]
end

required_nsbj(rnd::RAND) = rnd.parameter
