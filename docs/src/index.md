# QuantumOperatorAlgebra.jl

```@docs
QuantumOperatorAlgebra
```

## Species and generators

```@docs
Statistics
Species
fermion
boson
spin
majorana
isfermion
isboson
isspin
ismajorana
GeneratorKind
Generator
samemode
```

## Operators

```@docs
Operator
creation
annihilation
occupation
spinop
terms
QuantumOperatorAlgebra.TermsView
sortedterms
labels
degree
coefficient
constant
add!
map_coefficients
split_degree
hermitian_part
antihermitian_part
commutator
anticommutator
nested_commutator
map_labels
substitute
prune
Base.real(::Operator)
Base.filter(::Any, ::Operator)
```

## Ordering

```@docs
normal_order
isnormalordered
isequivalent
QuantumOperatorAlgebra.ishermitian(::Operator)
```

## Charges

```@docs
charge
charges
conserves
split_charge
fermion_parity
```

## Symmetry actions

```@docs
map_modes
transform
isinvariantunder
symmetrize
translation_canonical
majorana_to_fermion
```

## Wick's theorem and mean field

```@docs
GaussianState
vacuum
expectation
vacuum_expectation
meanfield
```

## Matrix-product input

```@docs
sitesplit
```

## Lowering

```@docs
lower
ModeBinding
sector_matrix
constrained_basis
```
