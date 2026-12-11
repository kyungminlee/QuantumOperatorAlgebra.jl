# QuantumOperatorAlgebra.jl

Symbolic algebra of fermion, boson, spin, and Majorana operators, written the
way one writes them on paper. No Hilbert space, basis, or bit layout is
involved until an operator is explicitly lowered to one.

## Installation

The package is registered in [KyungminLeeRegistry](https://github.com/kyungminlee/KyungminLeeRegistry.jl).

```julia-repl
pkg> registry add https://github.com/kyungminlee/KyungminLeeRegistry.jl.git
pkg> add QuantumOperatorAlgebra
```

## Usage

```julia
using QuantumOperatorAlgebra

c = fermion(:c)
b = boson(:b)
S = spin(:S)

hop  = c(1)' * c(2) + c(2)' * c(1)          # labels can be any value
heis = sum(S(1, a) * S(2, a) for a in (:x, :y, :z))

normal_order(c(1) * c(1)')                  # 1 - c†(1) c(1)
normal_order(commutator(S(1, :x), S(1, :y)))  # (0//1 + 1//1*im) Sᶻ(1), i.e. i Sᶻ(1)
isequivalent(heis, heis')                   # true
```

An operator is a sum of products of generators, stored as written. Nothing is
reordered or simplified until asked:

- `normal_order` applies the defining relations (anticommutation, commutation,
  su(2), `γ² = 1`) and orders each term as creation operators, spin operators
  (`S⁻ Sᶻ S⁺` per site), annihilation operators.
- `==` compares the stored terms; `isequivalent(a, b)` compares the operators.
- `terms`, `sortedterms`, `coefficient`, `constant`, `degree`, `split_degree`,
  `filter`, `map_coefficients`, `hermitian_part`, `add!` read and edit terms.
- `map_labels`, `map_modes`, `substitute`, `transform` rewrite an operator.

Things to know:

- Use one concrete label type per operator (all `Int`, or all
  `Tuple{Int, Symbol}`); mixed labels work but are slow, and terms then print
  in `repr` order.
- Fermions of different species anticommute.
- `op == 0` holds for a zero operator, but `hash(op) != hash(0)`.
- `filter(f, op)` calls `f(factors, coefficient)`.
- `sum` over many generators builds a new operator per addition; for large
  sums accumulate with `add!(op, term)`.
- Complex coefficients print in parentheses, rationals as `(1//2)`. Terms
  print in order of degree, then factors.

## Spin magnitude and boson cutoff

`spin(:S)` leaves the magnitude open: only the su(2) relations are used, and
the magnitude is fixed when the operator is lowered. `spin(:S; magnitude=1//2)`
additionally applies `S⁺S⁺ = 0`, `Sᶻ Sᶻ = 1/4` and so on. Those relations
produce halves, so with integer coefficients a result that is not an integer
throws; write `op // 1`. A boson cutoff exists only in a representation.

## Charges and sectors

```julia
N = (species, label) -> 1                   # particle number
conserves(N, hop)                           # true
charges(N, c(1)' + hop)                     # Set([0, 1])
split_charge(N, c(1)' + hop)                # charge => part of the operator
fermion_parity(c(1)')                       # -1
```

A charge is any function of the mode; `(s, l) -> l[2]` is twice Sᶻ for labels
`(site, ±1)`. A term of charge `Q` maps the sector `N` to `N + Q`. These
functions read the terms as stored; call `normal_order` first if terms may
cancel.

## Symmetries

```julia
mirror = op -> map_labels((s, l) -> 3 - l, op)
isinvariantunder(mirror, hop)               # true
symmetrize([identity, mirror], c(1)' * c(1))  # (1//2) c†(1) c(1) + (1//2) c†(2) c(2)

transform(g -> g', hop)                     # particle-hole conjugation
transform(f, op; antilinear=true)           # time reversal and other antiunitaries
```

`transform(f, op)` takes the image of each annihilation, Majorana, S⁺, and Sᶻ
generator and derives the rest by taking adjoints. It is a map of the algebra
only for canonical transformations; that is not checked. `map_modes` moves a
mode to another species and label (a spin flip between `c↑` and `c↓`).

`translation_canonical(op)` gives a canonical representative of
`Σ_R T_R(op)` for labels `(name, R)`, so two Hamiltonians written with
different choices of which bond belongs to which cell can be compared. It
assumes an infinite lattice.

## Wick's theorem and mean field

```julia
n(i) = c(i)' * c(i)
state = GaussianState(; rho=(a, b) -> a == b ? 0.5 : 0.0)
expectation(n(1) * n(2), state)             # 0.25
meanfield(n(1) * n(2), state)               # -0.25 + 0.5 c†(1) c(1) + 0.5 c†(2) c(2)
vacuum_expectation(c(1) * c(1)')            # 1
```

`rho(a, b) = ⟨a† b⟩` and `kappa(a, b) = ⟨a b⟩`, with `a`, `b` modes
`(species, label)`. This `rho` is the transpose of the Ring-Schuck density
matrix `ρ_ij = ⟨c_j† c_i⟩`. `meanfield` keeps the direct, exchange, and
pairing channels and the constant, so the result has the same expectation
value in `state` as the original. `GaussianState(pair)` takes all two-point
functions `⟨g1 g2⟩` directly (needed for Majoranas); they must be consistent
with the (anti)commutators.

## Majoranas

```julia
γ = majorana(:γ)
normal_order(γ(2) * γ(1))                   # -γ(1) γ(2)
majorana_to_fermion(im * γ(1) * γ(2), (s, l) -> (c, 1, l))   # normal-orders to 2 c†(1) c(1) - 1
```

## Matrix-product input

`sitesplit(op, layout)` splits every term into per-site factors with the
fermion sign from reordering folded into the coefficient, which is what an MPO
builder needs. Jordan-Wigner strings are not inserted.

## Lowering to a representation

The symbolic operator knows nothing about bits. `lower` binds it to a Hilbert
space, exactly: labels become sites, a spin gets its magnitude, a boson its
cutoff. Both targets are package extensions, loaded with the other package.

```julia
using QuantumHamiltonianParticle
lower(H, particle_hilbert_space)                    # species by name, label = site
lower(H, particle_hilbert_space; mode=(s, l) -> (l[2] == :↑ ? :up : :dn, l[1]))

using QuantumHamiltonian
lower(heis, spin_hilbert_space)                     # spin operators only
```

- `site(species, label)` gives the site; `mode(species, label)` gives
  `(species_name, site)` when the label carries the flavour; give one or the
  other, not both. `ModeBinding(hs; site)` or `ModeBinding(hs; mode)` packages
  a space with its placement.
- `fermion_sign=:global` (default) makes fermions of different species
  anticommute, as in the algebra. `:species` is the convention in which they
  commute; it gives the same matrix for operators that conserve the parity of
  each species.
- A magnitude or occupation the space cannot hold throws. Bosons are truncated
  at the site's maximum occupation.
- Majorana generators must be rewritten with `majorana_to_fermion` first.

With `QuantumHamiltonian` loaded:

```julia
basis = constrained_basis(hs, ntotal => 2)          # states with ntotal = 2
r2 = represent(hs, basis)
sector_matrix(c(1)', r3, r2)                        # rectangular: N = 2 → N = 3
isequivalent(a, b, r2)                              # equal on that subspace
```

`constrained_basis` takes diagonal operators. Together with the three-argument
`isequivalent` it covers parton constructions: with Abrikosov fermions and one
fermion per site, `S·S = 3/4` holds on the constrained subspace only.

## Mean-field input

For `HartreeFockBogoliubov`, the operator is converted to its term list. This
stays symbolic: `H` is one unit cell's worth of terms with labels
`(orbital, R)` (a bare `orbital` means `R = 0`), and the decoupling is done
afterwards by that package.

```julia
using HartreeFockBogoliubov: Spec
full_hamiltonian = Spec.FullHamiltonian(H, unitcell)
Operator(full_hamiltonian)   # and back
```
