export lower

"""
    lower(op, space; kwargs...)

Rewrite the symbolic operator `op` in the representation fixed by `space`.
This is where labels become positions, a spin gets its magnitude, and a boson
gets its cutoff. Methods are provided by package extensions.

With `QuantumHamiltonianParticle` loaded, `space` can be a
`ParticleHilbertSpace` and the result is a `ParticleProjectorSumOperator`:

    lower(op, hilbert_space; site=(species, label) -> site_index, atol=0)

Species are matched by name. Integer labels are site indices by default.
Fermions get a Jordan-Wigner string ordered by (species, site), so different
fermion species anticommute, as they do in [`normal_order`](@ref).

`lower` is reserved for exact changes of representation. The conversion to the
term list of `HartreeFockBogoliubov` is `Spec.FullHamiltonian(op, unitcell)`.
"""
function lower end
