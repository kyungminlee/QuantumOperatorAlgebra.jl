using Documenter, QuantumOperatorAlgebra

makedocs(;
    modules=[QuantumOperatorAlgebra],
    format=Documenter.HTML(),
    pages=[
        "Home" => "index.md",
    ],
    sitename="QuantumOperatorAlgebra.jl",
    authors="Kyungmin Lee",
)

if !("local" in ARGS)
    deploydocs(;
        repo="github.com/kyungminlee/QuantumOperatorAlgebra.jl",
        devbranch="main",
    )
end
