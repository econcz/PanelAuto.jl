using Documenter
using PanelAuto

checkout = ispath(joinpath(@__DIR__, "..", ".git"))
github = Remotes.GitHub("econcz", "PanelAuto.jl")
makedocs(;
    sitename = "PanelAuto.jl",
    authors = "Ilya Bolotov",
    modules = [PanelAuto],
    repo = github,
    remotes = checkout ? Dict() : nothing,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://econcz.github.io/PanelAuto.jl",
        edit_link = checkout ? "main" : nothing,
        repolink = "https://github.com/econcz/PanelAuto.jl",
        size_threshold = 400 * 2^10,
    ),
    pages = [
        "Home" => "index.md",
        "How PanelAuto Works" => "method.md",
        "Examples" => "examples.md",
        "User Reference" => "reference.md",
        "Troubleshooting and Limitations" => "troubleshooting.md",
        "Differences and Changes" => "versions.md",
        "Citing and License" => "citing.md",
        "API" => "api.md",
    ],
    checkdocs = :exports,
)

checkout && deploydocs(;
    repo = "github.com/econcz/PanelAuto.jl",
    devbranch = "main",
)
