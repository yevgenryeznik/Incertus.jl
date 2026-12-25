"""
    DLUD(a)
    DLUD(w, a)

Drop-the-Loser Urn Design (**DLUD**), Ivanova (2003).

`DLUD(a)` initializes the drop-the-loser urn design with immigration parameter `a > 0`
targeting `1:1` allocation; `DLUD(w, a)` targets the integer allocation ratio `w`.

The urn starts with one immigration ball and `wₖ` balls of each treatment type. A ball is
drawn at random: an immigration ball returns `a·wₖ` balls of each treatment type to the
urn and the draw is repeated; a treatment ball assigns that treatment and is not replaced.

DLUD is the one implemented procedure whose allocation probabilities depend on the urn
composition rather than on the treatment numbers alone, so it does not have the Markov
property and provides no [`allocation_prb`](@ref) method.

# Examples
```jldoctest
julia> DLUD([1, 2, 3, 4], 2)
DLUD(2): restricted randomization procedure, targeting 1:2:3:4 allocation in 4-arm trial.
```
"""
struct DLUD{T<:Real} <: RestrictedRandomization
    target::Vector{Int}
    parameter::T

    DLUD{T}(target::Vector{Int}, parameter::T) where {T<:Real} = new{T}(target, parameter)
end

function DLUD(target::AbstractVector{<:Real}, parameter::Real)
    _check_target(target, "DLUD"; integer = true)
    _check_positive(parameter, "a", "DLUD")
    w = simplify(target)
    return DLUD{typeof(parameter)}(w, parameter)
end
DLUD(parameter::Real) = DLUD([1, 1], parameter)

# The urn composition is stored as `Float64`, so a non-integer immigration parameter `a`
# works: with an `Int` urn, `nball .+= a .* w` threw an `InexactError` for any `a` that was
# not a whole number, even though the constructor accepted it.
function _simulate_one!(
    trt::AbstractMatrix,
    prb::AbstractMatrix,
    rnd::DLUD,
    nsbj::Int,
    rng::Random.AbstractRNG,
)
    w = rnd.target
    a = Float64(rnd.parameter)
    K = length(w)

    nball = Vector{Float64}(undef, K)
    @inbounds for k in 1:K
        nball[k] = Float64(w[k])
    end
    immigration = 1.0

    @inbounds for j in 1:nsbj
        while true
            total = immigration + sum(nball)
            if rand(rng) * total <= immigration
                # immigration ball drawn: replenish and draw again
                for k in 1:K
                    nball[k] += a * w[k]
                end
            else
                treatment_mass = sum(nball)
                for k in 1:K
                    prb[j, k] = nball[k] / treatment_mass
                end
                k = _sample_index_weighted(rng, nball, treatment_mass)
                trt[j, k] = one(eltype(trt))
                nball[k] -= 1
                break
            end
        end
    end
    return nothing
end
