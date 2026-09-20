using Documenter
using Incertus

DocMeta.setdocmeta!(Incertus, :DocTestSetup, :(using Incertus); recursive = true)

makedocs(
    sitename = "Incertus.jl",
    authors = "Yevgen Ryeznik and Oleksandr Sverdlov",
    modules = [Incertus],
    checkdocs = :exports,
    # Broken cross-references and failing doctests fail the build. `:missing_docs` is
    # tolerated for now so that adding an export does not break CI before its page entry
    # lands; tighten this to `warnonly = false` once the API has settled.
    warnonly = [:missing_docs],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical = "https://yevgenryeznik.github.io/Incertus.jl/stable/",
    ),
    pages = [
        "Home" => "index.md",
        "Two-arm trials" => "doc-01-one-to-one.md",
        "Unequal allocation" => "doc-02-unequal.md",
        "Implemented procedures" => "doc-03-implemented-procs.md",
        "Simulation" => "doc-04-simulation.md",
        "Operating characteristics" => "doc-05-op.md",
        "Visualization" => "doc-06-visualization.md",
        "Example: two-arm" => "doc-07-sim-example01.md",
        "Example: multi-arm" => "doc-07-sim-example02.md",
        "Auxiliary functions" => "doc-08-auxiliary.md",
    ],
)

deploydocs(repo = "github.com/yevgenryeznik/Incertus.jl.git", devbranch = "main")
