# QuantumOperatorAlgebra.jl

Symbolic algebra of fermion, boson, and spin operators, written the way one
writes them on paper. No Hilbert space, basis, or bit layout is involved.

```julia
using QuantumOperatorAlgebra

c = fermion(:c)
b = boson(:b)
S = spin(:S)

hop  = c(1)' * c(2) + c(2)' * c(1)          # labels can be any ordered type
heis = sum(S(1, a) * S(2, a) for a in (:x, :y, :z))

normal_order(c(1) * c(1)')                  # 1 + (-1) c†(1) c(1)
normal_order(commutator(S(1, :x), S(1, :y)))  # (i/2)·2Sᶻ → (0//1 + 1//1*im) Sᶻ(1)
isequivalent(heis, heis')                   # true
```

- `normal_order` applies the defining relations (anticommutation, commutation,
  su(2)) and orders each term as creation operators, spin operators
  (`S⁻ Sᶻ S⁺` per site), annihilation operators.
- `map_labels(f, op)` relabels modes (site permutations, translations).
- `substitute(f, op, identity)` replaces each generator by `f(g)` and evaluates;
  this is the route to matrices or bit-level operators.

The spin magnitude and any boson cutoff are properties of a representation and
are not known at this level.

## Lowering to a representation

The symbolic operator knows nothing about bits. `lower` binds it to a Hilbert
space, exactly: labels become bit positions, a spin gets its magnitude, a boson
its cutoff.

```julia
using QuantumHamiltonianParticle
projector_operator = lower(H, particle_hilbert_space)
```

## Mean-field input

For `HartreeFockBogoliubov`, the operator is converted to its term list. This
stays symbolic: `H` is one unit cell's worth of terms with labels
`(orbital, R)`, and the decoupling is done afterwards by that package.

```julia
using HartreeFockBogoliubov
full_hamiltonian = Spec.FullHamiltonian(H, unitcell)
Operator(full_hamiltonian)   # and back
```

Both are package extensions, loaded when the other package is.
