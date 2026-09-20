"""
    OperatingCharacteristic

A simulated operating characteristic, evaluated for one or more randomization procedures.

The underlying table is a `DataFrame` whose columns are the procedures (named by their
[`label`](@ref)) and whose rows are allocation steps --- or, for the distribution of the
final imbalance, simulation runs. Convert it with `DataFrame(oc)`, index it directly with
`oc[:, "CRD"]`, or pass it to `plot` (a plot recipe is provided, so no `Plots` dependency
is needed to define it).

# Fields
- `name`: a human-readable name for the characteristic, used as the default axis label.
- `xname`: what a row represents (`"allocation step"` or `"simulation run"`).
- `data`: the `DataFrame` of values.
"""
struct OperatingCharacteristic
    name::String
    xname::String
    data::DataFrames.DataFrame
end

function _oc(
    name::AbstractString,
    xname::AbstractString,
    values::AbstractMatrix{<:Real},
    labels::AbstractVector{<:AbstractString},
)
    return OperatingCharacteristic(
        String(name),
        String(xname),
        DataFrames.DataFrame(Float64.(values), _unique_labels(labels)),
    )
end

"""
    DataFrames.DataFrame(oc::OperatingCharacteristic)

Return the underlying `DataFrame` of an operating characteristic.
"""
DataFrames.DataFrame(oc::OperatingCharacteristic) = oc.data

Base.getindex(oc::OperatingCharacteristic, args...) = getindex(oc.data, args...)
Base.names(oc::OperatingCharacteristic) = names(oc.data)
Base.size(oc::OperatingCharacteristic) = size(oc.data)
Base.size(oc::OperatingCharacteristic, d::Integer) = size(oc.data, d)

function Base.show(io::IO, oc::OperatingCharacteristic)
    print(io, "OperatingCharacteristic($(oc.name), $(size(oc.data, 1))×$(size(oc.data, 2)))")
    return nothing
end

function Base.show(io::IO, mime::MIME"text/plain", oc::OperatingCharacteristic)
    println(io, oc.name, " (rows: ", oc.xname, ")")
    show(io, mime, oc.data)
    return nothing
end

#####
##### Shared computational kernels
#####
#
# Every balance characteristic is a functional of the same n×S matrix of imbalances, and
# every randomness characteristic is a functional of the n×K×S probability array. The
# kernels below each make a single pass over the simulation output, so computing four
# characteristics costs one traversal each rather than four traversals plus the repeated
# `cumsum` the previous implementation performed inside `calc_imb`.

"""
    _is_two_arm_equal(target) -> Bool

Whether the simple signed imbalance ``D(j) = N_1(j) - N_2(j)`` applies, as opposed to the
Euclidean distance to the target allocation used in the general case.
"""
_is_two_arm_equal(target::AbstractVector{<:Real}) =
    length(target) == 2 && target[1] == target[2]

"""
    _imbalance(sr) -> Matrix{Float64}

The `n × S` matrix of imbalances: the signed imbalance ``D(j)`` for a two-arm trial with
equal allocation, and the Euclidean distance ``d(j) = \\|N(j) - j\\rho\\|`` otherwise.
"""
function _imbalance(sr::SimulatedRandomization)
    n, K, S = size(sr.trt)
    trt = sr.trt
    ρ = target_proportions(sr.target)
    two_arm = _is_two_arm_equal(sr.target)

    out = Matrix{Float64}(undef, n, S)
    N = Vector{Int}(undef, K)
    @inbounds for s in 1:S
        fill!(N, 0)
        for j in 1:n
            for k in 1:K
                N[k] += trt[j, k, s]
            end
            if two_arm
                out[j, s] = N[1] - N[2]
            else
                acc = 0.0
                for k in 1:K
                    δ = N[k] - j * ρ[k]
                    acc += δ * δ
                end
                out[j, s] = sqrt(acc)
            end
        end
    end
    return out
end

"""
    _cummean(v) -> Vector{Float64}

The running average `[mean(v[1:j]) for j in eachindex(v)]`.
"""
_cummean(v::AbstractVector{<:Real}) = cumsum(v) ./ (1:length(v))

"""
    _combine(f, sr::Vector{SimulatedRandomization}) -> Matrix{Float64}

Apply a per-procedure characteristic `f` across a vector of simulation outputs and collect
the results column-wise.

Uses `reduce(hcat, ...)` rather than `hcat(xs...)`: splatting a vector whose length is only
known at run time forces a dynamic dispatch over a tuple of that length, which is
needlessly expensive for the thousands of columns a large simulation study produces.
"""
function _combine(f, sr::AbstractVector{<:SimulatedRandomization})
    cols = [Float64.(f(item)) for item in sr]
    n = length(first(cols))
    all(c -> length(c) == n, cols) ||
        _argerr("the simulated procedures produced characteristics of differing lengths.")
    out = Matrix{Float64}(undef, n, length(cols))
    @inbounds for (i, c) in enumerate(cols)
        out[:, i] = c
    end
    return out
end

_labels(sr::AbstractVector{<:SimulatedRandomization}) = [item.label for item in sr]
