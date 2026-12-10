export translation_canonical

_default_cell(species, label) = label[2]
_default_translate(species, label, shift) = (label[1], label[2] .+ shift)

"""
    translation_canonical(op; cell, translate)

Canonical representative of the translation-invariant operator
`Σ_R T_R(op)`, where `op` holds one unit cell's worth of terms. Every term
is normal-ordered and then translated so that the lexicographically
smallest cell it touches is the origin; equal terms are merged. Two
operators generate the same translation sum if (not only if, when the
relations of the algebra leave more than one normal form) their canonical
representatives are equal, so

    isequivalent(translation_canonical(a), translation_canonical(b))

compares two Hamiltonians written with different choices of which bond
belongs to which cell. Constants are kept as they are (per unit cell).

The lattice is taken to be infinite: on a finite periodic lattice,
translates can coincide or cancel and this form is not canonical. The
adjoint of a canonical form is in general not canonical; apply
`translation_canonical` again.

`cell(species, label)` returns the cell of a mode as a tuple of integers
and `translate(species, label, shift)` the label moved by `shift`. The
defaults read labels of the form `(name, R)` with `R` a tuple.
"""
function translation_canonical(op::Operator; cell=_default_cell, translate=_default_translate)
    nop = normal_order(op)
    L = _labeltype(typeof(nop))
    S = typeof(nop).parameters[2]
    items = map(collect(nop.terms)) do (fs, c)
        isempty(fs) && return (Generator[fs...], c)
        origin = minimum(cell(g.species, g.label) for g in fs)
        shift = map(-, origin)
        (Generator[Generator(g.species, g.kind, translate(g.species, g.label, shift)) for g in fs], c)
    end
    return normal_order(_collect(items, L, S))
end
