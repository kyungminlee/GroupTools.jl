using Documenter
using GroupTools

makedocs(
    modules=[GroupTools],
    doctest=true,
    sitename="GroupTools.jl",
    format=Documenter.HTML(prettyurls=!("local" in ARGS)),
    authors="Kyungmin Lee",
    warnonly=[:missing_docs],
    checkdocs=:all,
    pages = [
       "Home" => "index.md",
       "API" => "api.md",
    ]
)

deploydocs(;
    repo="github.com/kyungminlee/GroupTools.jl.git",
    devbranch="main",
)
