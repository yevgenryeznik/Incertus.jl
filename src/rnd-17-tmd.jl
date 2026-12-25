"""
    TMD(n)
    TMD(w, n)

Truncated Multinomial Design (**TMD**), Rukhin (2007).

`TMD(n)` initializes a truncated multinomial design targeting `1:1` allocation in a trial
of sample size `n`; `TMD(w, n)` targets the allocation ratio `w`. Subjects are assigned
with probabilities proportional to `w` restricted to the arms that have not yet reached
their target sample size, so the design attains the target allocation exactly at `n`.

The sample size must be a multiple of `sum(w)`; otherwise the per-arm targets `n·ρₖ` are
not integers and the design cannot attain the target allocation.

# Examples
```jldoctest
julia> TMD([1, 2, 3], 12)
TMD(12): restricted randomization procedure, targeting 1:2:3 allocation in 3-arm trial.
```
"""
struct TMD{T<:Integer} <: RestrictedRandomization
    target::Vector{T}
    parameter::Int

    TMD{T}(target::Vector{T}, parameter::Int) where {T<:Integer} = new{T}(target, parameter)
end

function TMD(target::AbstractVector{<:Real}, parameter::Integer)
    _check_target(target, "TMD"; integer = true)
    _check_positive(parameter, "n", "TMD")
    w = simplify(target)
    W = sum(w)
    if parameter % W != 0
        _argerr(
            "TMD: the sample size (n = $parameter) must be a multiple of sum(w) = $W so " *
            "that each arm has an integer target sample size; got n/sum(w) = " *
            "$(parameter / W).",
        )
    end
    return TMD{eltype(w)}(w, Int(parameter))
end
TMD(parameter::Integer) = TMD([1, 1], parameter)

"""
    allocation_prb(rnd::TMD, N)

Allocation probabilities for TMD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::TMD, N::AbstractVector{<:Integer})
    w = rnd.target
    nsbj = rnd.parameter
    W = sum(w)

    # target sample size per arm; exact integers because of the constructor's check
    nk = [div(nsbj * w[k], W) for k in eachindex(w)]

    num = [N[k] < nk[k] ? Float64(w[k]) : 0.0 for k in eachindex(w)]
    return num ./ sum(num)
end

required_nsbj(rnd::TMD) = rnd.parameter
