"""
    CRD([w])

Completely Randomized Design (**CRD**).

`CRD()` initializes complete randomization targeting `1:1` allocation; `CRD(w)` targets the
allocation ratio specified by `w`. Under CRD every subject is assigned independently with
probabilities equal to the target allocation proportions, so CRD is the most random --- and
least balanced --- procedure available.

# Examples
```jldoctest
julia> CRD()
CRD: complete randomization procedure, targeting 1:1 allocation in 2-arm trial.

julia> CRD([1, 2, 3])
CRD: complete randomization procedure, targeting 1:2:3 allocation in 3-arm trial.
```
"""
struct CRD{S<:Real} <: CompleteRandomization
    target::Vector{S}

    CRD{S}(target::Vector{S}) where {S<:Real} = new{S}(target)
end

function CRD(target::AbstractVector{<:Real})
    _check_target(target, "CRD")
    w = simplify(target)
    return CRD{eltype(w)}(w)
end
CRD() = CRD([1, 1])

"""
    allocation_prb(rnd::CRD)
    allocation_prb(rnd::CRD, N)

Allocation probabilities for CRD. They are constant over the trial, so the treatment
numbers `N` are accepted (for a uniform interface with the restricted procedures) but
ignored.
"""
allocation_prb(rnd::CRD) = target_proportions(rnd.target)
allocation_prb(rnd::CRD, ::AbstractVector{<:Integer}) = allocation_prb(rnd)
