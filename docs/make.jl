using Documenter
using Incertus

DocMeta.setdocmeta!(Incertus, :DocTestSetup, :(using Incertus); recursive = true)

makedocs(
    sitename = "Incertus.jl",
    authors = "Yevgen Ryeznik and Oleksandr Sverdlov",
    modules = [Incertus],
    checkdocs = :exports,
    # Strict: any Documenter warning fails the build. All 47 exported symbols appear in
    # a `@docs` block, and the local build is warning-free, so this holds today; if you
    # add an export, add its documentation entry in the same commit.
    warnonly = false,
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
