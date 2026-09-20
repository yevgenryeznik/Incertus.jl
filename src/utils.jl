#####
##### Formatting of procedure parameters
#####

"""
    as_string(parameter) -> String

Render a randomization procedure's parameter for use in a label.

Rational parameters keep their exact `p/q` form; floating-point parameters are rendered to
six significant digits. (The parameter is deliberately *not* rounded to two decimal places:
labels are used as column names for simulation output, so two procedures differing only in
their parameter must not collapse onto the same label.)
"""
as_string(p::Rational) = "$(numerator(p))/$(denominator(p))"
as_string(p::Integer) = string(p)
as_string(p::AbstractFloat) = isinteger(p) ? string(Int(p)) : string(round(p; sigdigits = 6))
as_string(p::Real) = string(p)
as_string(p::Number) = string(p)

#####
##### Labels
#####

"""
    label(rnd::Randomization) -> String

Return a short label identifying a randomization procedure and its parameters, e.g.
`"EBCD(2/3)"`. Labels are used as column names in simulation output, so they include every
parameter that distinguishes one instance of a procedure from another.

# Examples
```jldoctest
julia> label(DLUD([1, 2, 3, 4], 2))
"DLUD(2)"

julia> label(CRD())
"CRD"

julia> label(RAND(20))
"RAND(20)"
```
"""
function label(rnd::Randomization)
    procedure = string(nameof(typeof(rnd)))
    fields = fieldnames(typeof(rnd))
    values = [as_string(getfield(rnd, f)) for f in fields if f !== :target]
    isempty(values) && return procedure
    return procedure * "(" * join(values, ", ") * ")"
end

"""
    _unique_labels(labels)

Ensure a set of procedure labels can be used as column names, raising an informative error
when two simulated procedures share a label.
"""
function _unique_labels(labels::AbstractVector{<:AbstractString})
    if length(unique(labels)) != length(labels)
        dups = unique([l for l in labels if count(==(l), labels) > 1])
        _argerr(
            "the simulated procedures do not have distinct labels (duplicated: " *
            join(dups, ", ") *
            "). Simulation output is keyed by label, so each procedure passed to " *
            "`simulate` must be distinguishable.",
        )
    end
    return String.(labels)
end

#####
##### Display
#####
#
# Julia convention: the two-argument `show` is the compact, single-line form used inside
# containers and in string interpolation; the multi-line form belongs to the
# `MIME"text/plain"` method. The previous implementation printed a multi-line description
# from the two-argument method and wrote it to `stdout` rather than to `io`.

function Base.show(io::IO, rnd::Randomization)
    print(io, label(rnd))
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", rnd::Randomization)
    target = rnd.target
    tar = join(target, ":")
    ntrt = length(target)
    class = rnd isa CompleteRandomization ? "complete" : "restricted"
    print(
        io,
        "$(label(rnd)): $(class) randomization procedure, targeting $(tar) allocation " *
        "in $(ntrt)-arm trial.",
    )
    return nothing
end
