export lower, ModeBinding, sector_matrix, constrained_basis

"""
    lower(op, space; kwargs...)

Rewrite the symbolic operator `op` in the representation fixed by `space`.
This is where labels become positions, a spin gets its magnitude, and a boson
gets its cutoff. Methods are provided by package extensions.

With `QuantumHamiltonianParticle` loaded, `space` can be a
`ParticleHilbertSpace` and the result is a `ParticleProjectorSumOperator`:

    lower(op, hs; site, mode, fermion_sign=:global, eltype=nothing, atol=0)

- `site(species, label) -> site_index`: species are matched to the particles
  of the space by name. Integer labels are site indices by default.
- `mode(species, label) -> (particle_name, site_index)`: the general form,
  for when the particle is encoded in the label, e.g. `c((i, :up))` going to
  the particle `:up`. Give `site` or `mode`, not both.
- `fermion_sign = :global` (default) orders the Jordan-Wigner string by
  (particle, site), so fermions of different particles anticommute, as they
  do in [`normal_order`](@ref). `:species` keeps the string within one
  particle, so different particles commute; that is the convention of
  operators built by `QuantumHamiltonianParticle` itself.
- `eltype`: scalar type of the result; by default real when every
  coefficient is real.
- `atol`: matrix elements of magnitude at most `atol` are dropped.

Two different symbolic modes landing on the same (particle, site), a
generator landing on a site that cannot hold its particle, a spin species
whose magnitude differs from that of the space, and Majorana generators
(rewrite them with [`majorana_to_fermion`](@ref) first) are errors.

A boson is truncated at the cutoff of the space: lowered operators satisfy
`[b, b†] = 1` only below the highest occupation.

With `QuantumHamiltonian` loaded, a spin-only operator can be lowered to a
`QuantumHamiltonian.HilbertSpace` whose sites are spins, largest Sᶻ first:

    lower(op, hs; site=(species, label) -> site_index)

`lower` is reserved for exact changes of representation. The conversion to the
term list of `HartreeFockBogoliubov` is `Spec.FullHamiltonian(op, unitcell)`.
"""
function lower end

"""
    ModeBinding(space; kwargs...)

A representation together with the keyword arguments that tie symbolic
modes to it, so that the choice is made once:

    binding = ModeBinding(hs; mode=(s, l) -> (l[2], l[1]))
    lower(h, binding); lower(n, binding)
"""
struct ModeBinding{T, K<:NamedTuple}
    space::T
    options::K
end
ModeBinding(space; kwargs...) = ModeBinding(space, values(kwargs))

lower(op::Operator, b::ModeBinding; kwargs...) = lower(op, b.space; b.options..., kwargs...)

"""
    sector_matrix(op, row_representation, col_representation; T=ComplexF64, kwargs...)

Sparse matrix of `op` from the basis of `col_representation` to that of
`row_representation`, for operators that leave a sector: a single `c†`
between the N and N+1 particle sectors for a spectral function, `S⁺`
between Sᶻ sectors. `op` is a bit-level operator or a symbolic
[`Operator`](@ref) (lowered with `kwargs`). Components leaving the row
basis are dropped; use [`charge`](@ref) and [`split_charge`](@ref) to pick
the right target sector. Provided by the `QuantumHamiltonianParticle`
extension.
"""
function sector_matrix end

"""
    constrained_basis(representation_or_space, G₁ => g₁, G₂ => g₂, ...; atol=0, kwargs...)

Basis states (bit strings, sorted) on which every operator `Gᵢ` is diagonal
with value `gᵢ`, for local constraints such as one parton per site,
`n(i) => 1`, or a Gauss law. The `Gᵢ` are symbolic operators, lowered with
`kwargs`; each must be diagonal in the occupation basis. Pass the result to
`represent(space, basis)`. Provided by the `QuantumHamiltonianParticle`
extension.
"""
function constrained_basis end
