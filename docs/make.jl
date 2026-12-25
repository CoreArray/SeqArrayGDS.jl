using Documenter
using SeqArrayGDS

DocMeta.setdocmeta!(SeqArrayGDS, :DocTestSetup, :(using SeqArrayGDS); recursive=true)

makedocs(
    sitename = "SeqArrayGDS.jl",
    authors = "SeqArrayGDS.jl contributors",
    modules = [SeqArrayGDS],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical = "https://CoreArray.github.io/SeqArrayGDS.jl",
    ),
    pages = ["Home" => "index.md"],
    checkdocs = :exports,
)

deploydocs(
    repo = "github.com/CoreArray/SeqArrayGDS.jl",
    devbranch = "master",
    push_preview = true,
)
