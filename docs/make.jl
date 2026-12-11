using Documenter, QuantumOperatorAlgebra

makedocs(;
    modules=[QuantumOperatorAlgebra],
    doctest=true,
    checkdocs=:all,
    format=Documenter.HTML(prettyurls=!("local" in ARGS)),
    pages=[
        "Home" => "index.md",
    ],
    sitename="QuantumOperatorAlgebra.jl",
    authors="Kyungmin Lee",
)

if !("local" in ARGS)
    deploydocs(;
        repo="github.com/kyungminlee/QuantumOperatorAlgebra.jl.git",
        devbranch="main",
    )
end
