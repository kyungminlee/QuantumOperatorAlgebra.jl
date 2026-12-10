using Documenter, QuantumOperatorAlgebra

makedocs(;
    modules=[QuantumOperatorAlgebra],
    format=Documenter.HTML(),
    pages=[
        "Home" => "index.md",
    ],
    sitename="QuantumOperatorAlgebra.jl",
    authors="Kyungmin Lee",
    warnonly=[:missing_docs],
)

deploydocs(;
    repo="github.com/kyungminlee/QuantumOperatorAlgebra.jl",
    devbranch="main",
)
