"""
    QuantumOperatorAlgebra

Symbolic algebra of fermion, boson, spin, and Majorana operators.

Operators here are sums of products of generators attached to labelled modes.
Nothing in this package knows about a Hilbert space, a basis, a site ordering,
the magnitude of a spin, or a boson occupation cutoff. Those belong to a
representation, which is reached by [`substitute`](@ref) or by a lowering
defined in another package.
"""
module QuantumOperatorAlgebra

using LinearAlgebra

include("species.jl")
include("generator.jl")
include("operator.jl")
include("ordering.jl")
include("show.jl")
include("charge.jl")
include("wick.jl")
include("transform.jl")
include("sites.jl")
include("translation.jl")
include("lower.jl")

end # module
