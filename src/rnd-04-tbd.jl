"""
    TBD(n)

Truncated Binomial Design (**TBD**).

`TBD(n)` initializes a truncated binomial design targeting `1:1` allocation in a trial of
sample size `n`: subjects are assigned by fair coin tossing until one arm has received
`n/2` subjects, after which the remaining subjects are assigned deterministically to the
other arm.

See [`TMD`](@ref) for the multi-arm generalization.

# Examples
```jldoctest
julia> TBD(20)
TBD(20): restricted randomization procedure, targeting 1:1 allocation in 2-arm trial.
```
"""
struct TBD{T<:Real} <: RestrictedRandomization
    target::Vector{T}
    parameter::Int

    TBD{T}(target::Vector{T}, parameter::Int) where {T<:Real} = new{T}(target, parameter)
end

function TBD(target::AbstractVector{<:Real}, parameter::Integer)
    _check_target(target, "TBD"; two_arm = true, equal = true)
    _check_positive(parameter, "n", "TBD")
    if parameter % 2 != 0
        _argerr("TBD: the sample size (n = $parameter) must be even.")
    end
    w = simplify(target)
    return TBD{eltype(w)}(w, Int(parameter))
end
TBD(parameter::Integer) = TBD([1, 1], parameter)

"""
    allocation_prb(rnd::TBD, N)

Allocation probabilities for TBD, given the vector `N` of current treatment numbers.
"""
function allocation_prb(rnd::TBD, N::AbstractVector{<:Integer})
    nsbj = rnd.parameter
    P = max(N[1], N[2]) < nsbj / 2 ? 0.5 : (N[1] < N[2] ? 1.0 : 0.0)
    return [P, 1 - P]
end

required_nsbj(rnd::TBD) = rnd.parameter
