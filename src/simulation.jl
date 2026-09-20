"""
    SimulatedRandomization

The output of simulating a randomization procedure.

# Fields
- `rnd`: the randomization procedure that was simulated.
- `target`: the target allocation ratio.
- `label`: a `String` describing the simulated procedure (used as a column name).
- `trt`: an ``n \\times K \\times S`` array of treatment assignments in one-hot form;
  `trt[j, k, s] == 1` when subject `j` was assigned to arm `k` in simulation run `s`.
- `prb`: an ``n \\times K \\times S`` array of conditional allocation probabilities;
  `prb[j, k, s]` is the probability with which arm `k` was offered to subject `j` in run
  `s`, i.e. the value used to *make* that assignment.

Here ``n`` is the number of subjects, ``K`` the number of arms and ``S`` the number of
simulation runs.

!!! note
    `trt` has element type `Int8`. Treatment assignments are indicators, so eight bits are
    ample, and for realistic simulation sizes this reduces the memory footprint of the
    array by a factor of eight.
"""
struct SimulatedRandomization{R<:Randomization,S<:Real}
    rnd::R
    target::Vector{S}
    label::String
    trt::Array{Int8,3}
    prb::Array{Float64,3}
end

"""
    nsubjects(sr::SimulatedRandomization) -> Int

The number of subjects per simulation run.
"""
nsubjects(sr::SimulatedRandomization) = size(sr.trt, 1)

"""
    narms(sr::SimulatedRandomization) -> Int

The number of treatment arms.
"""
narms(sr::SimulatedRandomization) = size(sr.trt, 2)

"""
    nsimulations(sr::SimulatedRandomization) -> Int

The number of simulation runs.
"""
nsimulations(sr::SimulatedRandomization) = size(sr.trt, 3)

function Base.show(io::IO, sr::SimulatedRandomization)
    print(
        io,
        "SimulatedRandomization($(sr.label), n=$(nsubjects(sr)), K=$(narms(sr)), " *
        "nsim=$(nsimulations(sr)))",
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", sr::SimulatedRandomization)
    println(io, "Simulation output for $(sr.label)")
    println(io, "  subjects   (n)    : ", nsubjects(sr))
    println(io, "  arms       (K)    : ", narms(sr))
    println(io, "  simulations(S)    : ", nsimulations(sr))
    println(io, "  target allocation : ", join(sr.target, ":"))
    print(io, "  fields            : `trt` (assignments), `prb` (allocation probabilities)")
    return nothing
end

"""
    assignments(sr::SimulatedRandomization; run = 1) -> Vector{Int}

Return a single randomization sequence as a vector of arm indices, one entry per subject.

This decodes the one-hot `trt` array, which is what most users of a randomization package
actually want from it.

# Examples
```julia-repl
julia> sr = simulate(PBD(2), 8, 1);

julia> assignments(sr)
8-element Vector{Int64}:
 2
 1
 1
 2
 1
 2
 2
 1
```
"""
function assignments(sr::SimulatedRandomization; run::Integer = 1)
    n, K, S = size(sr.trt)
    if !(1 <= run <= S)
        _argerr("`run` must be between 1 and $S; got $run.")
    end
    out = Vector{Int}(undef, n)
    @inbounds for j in 1:n
        for k in 1:K
            if sr.trt[j, k, run] == 1
                out[j] = k
                break
            end
        end
    end
    return out
end

#####
##### Sample-size requirements
#####

"""
    required_nsbj(rnd) -> Union{Nothing,Int}

The sample size a procedure is defined for, or `nothing` when the procedure is defined for
any sample size. Procedures parameterized by the trial size (`RAND`, `TBD`, `TMD`) cannot
be simulated beyond that size: their allocation probabilities are not defined there.
"""
required_nsbj(::Randomization) = nothing

function _check_nsbj(rnd::Randomization, nsbj::Integer)
    if nsbj < 1
        _argerr("the number of subjects must be positive; got $nsbj.")
    end
    req = required_nsbj(rnd)
    if req !== nothing && nsbj > req
        _argerr(
            "$(label(rnd)) is defined for a trial of $req subjects, but the simulation " *
            "requested $nsbj. Simulating beyond the design's sample size is not defined " *
            "(the allocation probabilities degenerate).",
        )
    end
    return nothing
end

#####
##### Single-replication kernels
#####

function _simulate_one!(
    trt::AbstractMatrix,
    prb::AbstractMatrix,
    rnd::Randomization,
    nsbj::Int,
    rng::Random.AbstractRNG,
)
    K = length(rnd.target)
    N = zeros(Int, K)
    @inbounds for j in 1:nsbj
        p = allocation_prb(rnd, N)
        _check_allocation_prb(p, rnd, j)
        for k in 1:K
            prb[j, k] = p[k]
        end
        k = _sample_index(rng, p)
        trt[j, k] = one(Int8)
        N[k] += 1
    end
    return nothing
end

# Complete randomization has constant allocation probabilities, so they are computed once
# per replication rather than once per subject.
function _simulate_one!(
    trt::AbstractMatrix,
    prb::AbstractMatrix,
    rnd::CRD,
    nsbj::Int,
    rng::Random.AbstractRNG,
)
    p = allocation_prb(rnd)
    _check_allocation_prb(p, rnd, 1)
    K = length(p)
    @inbounds for j in 1:nsbj
        for k in 1:K
            prb[j, k] = p[k]
        end
        k = _sample_index(rng, p)
        trt[j, k] = one(Int8)
    end
    return nothing
end

#####
##### simulate
#####

"""
    simulate(rnd, nsbj, nsim, seed = 314159; threaded = true, showprogress = true)

Simulate a randomization procedure (or a vector of procedures).

# Arguments
- `rnd`: a `Randomization` instance, or a `Vector` of them.
- `nsbj`: the number of subjects per simulation run.
- `nsim`: the number of simulation runs.
- `seed`: seed for the random number generator; the default makes results reproducible.

# Keywords
- `threaded`: run the independent replications on all available threads. Results do **not**
  depend on the number of threads (see below).
- `showprogress`: display a progress meter.

# Result
A [`SimulatedRandomization`](@ref), or a `Vector` of them.

# Reproducibility
Each replication is driven by its own `Xoshiro` generator, seeded from a master generator
created from `seed`. Output is therefore bit-for-bit reproducible regardless of how many
threads Julia was started with, and identical seeds across different procedures give
*common random numbers*, which sharpens comparisons between designs.

`simulate` does not touch Julia's global random number generator.

!!! compat "Changed in 0.1.0"
    Earlier development versions called `Random.seed!` on the global RNG and drew from it.
    Sequences generated by this version therefore differ from those produced by the
    pre-release code for the same seed; the statistical properties are unchanged.

# Examples
```julia-repl
julia> sr = simulate(PBD(2), 8, 1_000; showprogress = false);

julia> nsubjects(sr), narms(sr), nsimulations(sr)
(8, 2, 1000)
```
"""
function simulate(
    rnd::Randomization,
    nsbj::Integer,
    nsim::Integer,
    seed::Integer = 314159;
    threaded::Bool = true,
    showprogress::Bool = true,
)
    _check_nsbj(rnd, nsbj)
    if nsim < 1
        _argerr("the number of simulation runs must be positive; got $nsim.")
    end

    n = Int(nsbj)
    S = Int(nsim)
    w = rnd.target
    K = length(w)

    trt = zeros(Int8, n, K, S)
    prb = zeros(Float64, n, K, S)

    # Per-replication seeds drawn up front: this decouples the result from the scheduling
    # order, so the output is identical whether or not the loop runs in parallel.
    master = Random.Xoshiro(seed)
    seeds = rand(master, UInt64, S)

    progress =
        showprogress ? ProgressMeter.Progress(S; desc = "$(label(rnd)): ", dt = 0.5) :
        nothing

    if threaded && Threads.nthreads() > 1
        Threads.@threads for s in 1:S
            rng = Random.Xoshiro(seeds[s])
            _simulate_one!(view(trt, :, :, s), view(prb, :, :, s), rnd, n, rng)
            progress === nothing || ProgressMeter.next!(progress)
        end
    else
        for s in 1:S
            rng = Random.Xoshiro(seeds[s])
            _simulate_one!(view(trt, :, :, s), view(prb, :, :, s), rnd, n, rng)
            progress === nothing || ProgressMeter.next!(progress)
        end
    end
    progress === nothing || ProgressMeter.finish!(progress)

    return SimulatedRandomization(rnd, w, label(rnd), trt, prb)
end

function simulate(
    rnd::AbstractVector{<:Randomization},
    nsbj::Integer,
    nsim::Integer,
    seed::Integer = 314159;
    kwargs...,
)
    isempty(rnd) && _argerr("at least one randomization procedure must be provided.")
    _unique_labels([label(item) for item in rnd])
    return [simulate(item, nsbj, nsim, seed; kwargs...) for item in rnd]
end
