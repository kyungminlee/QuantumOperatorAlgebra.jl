module QuantumOperatorAlgebraHFBExt

using QuantumOperatorAlgebra
using QuantumOperatorAlgebra: Generator, Species, Operator
using QuantumOperatorAlgebra: CREATION, ANNIHILATION
import HartreeFockBogoliubov as HFBPkg
using HartreeFockBogoliubov: UnitCell, hasorbital, getorbitalindex, getorbitalname
using HartreeFockBogoliubov: numorbitals, dimension
using HartreeFockBogoliubov.Spec: FullHamiltonian
using HartreeFockBogoliubov.Spec: HoppingDiagonal, HoppingOffdiagonal
using HartreeFockBogoliubov.Spec: InteractionDiagonal, InteractionOffdiagonal
using HartreeFockBogoliubov.Spec: Pairing, addpairing!
using HartreeFockBogoliubov.Spec: addhopping!, addinteraction!

const QOA = QuantumOperatorAlgebra

_iscell(R, D::Integer) = (R isa Union{Tuple, AbstractVector}) && length(R) == D && all(x -> x isa Integer, R)

# Default reading of a label: an orbital name of the unit cell (home cell), or
# a pair `(name, R)` with `R` the integer unit-cell coordinates.
function _default_orbital(uc::UnitCell{<:Any, O}) where {O}
    D = dimension(uc)
    return function (s::Species, label)
        if label isa O && hasorbital(uc, label)
            return (label, zeros(Int, D))
        elseif label isa Tuple && length(label) == 2 && _iscell(label[2], D) &&
               label[1] isa O && hasorbital(uc, label[1])
            return (label[1], collect(Int, label[2]))
        end
        throw(ArgumentError(
            "cannot read label $(repr(label)) of species $(s.name) as an orbital or " *
            "(orbital, R); pass `orbital = (species, label) -> (name, R)`"
        ))
    end
end

function _locate(g::Generator, uc::UnitCell{<:Any, O}, orbital) where {O}
    QOA.isfermion(g.species) || throw(ArgumentError(
        "species $(g.species.name) is not a fermion; " *
        "a FullHamiltonian holds fermions only"
    ))
    (name, R) = orbital(g.species, g.label)
    if name isa Integer && !(name isa O)
        i = Int(name)
        1 <= i <= numorbitals(uc) || throw(ArgumentError("orbital index $i not in the unit cell"))
    else
        hasorbital(uc, name) || throw(ArgumentError("orbital $(repr(name)) not in the unit cell"))
        i = getorbitalindex(uc, name)
    end
    _iscell(R, dimension(uc)) || throw(ArgumentError(
        "unit cell coordinates $(repr(R)) do not match dimension $(dimension(uc))"
    ))
    return (i, NTuple{dimension(uc), Int}(R))
end

# The operator with every label replaced by (orbital index, R), so that
# labels written in different shapes ("A" and ("A", (1,))) can be ordered.
function _located(op::Operator{L, S}, uc::UnitCell, orbital) where {L, S}
    D = dimension(uc)
    L2 = Tuple{Int, NTuple{D, Int}}
    cache = Dict{Generator{L}, Generator{L2}}()
    conv(g) = get!(() -> Generator{L2}(g.species, g.kind, _locate(g, uc, orbital)), cache, g)
    return Operator{L2, S}(Generator{L2}[conv(g) for g in fs] => c for (fs, c) in QOA.terms(op))
end

function _conjugate_amplitude(nop::Operator, key, v, atol)
    ckey = [Generator(g.species, g.kind == CREATION ? ANNIHILATION : CREATION, g.label)
            for g in Iterators.reverse(key)]
    w = get(nop.terms, ckey, zero(v))
    isapprox(w, conj(v); atol=atol, rtol=sqrt(eps(Float64))) || throw(ArgumentError(
        "operator is not Hermitian: a term has amplitude $v " *
        "and its Hermitian conjugate has $w"
    ))
    return ckey
end

"""
    FullHamiltonian(op::Operator, unitcell; orbital=(species, label) -> (name, R), atol=0)

Convert a symbolic operator to the term list of `HartreeFockBogoliubov`.

`op` holds one unit cell's worth of terms, Hermitian conjugates written out;
the Hamiltonian is understood as its sum over lattice translations. It must be
Hermitian, fermionic, and at most quartic; the quartic terms must conserve
the particle number, while a quadratic term `Δ c†(a) c†(b) + h.c.` becomes a
fixed `Pairing`. By default a
label is an orbital name (home cell) or a pair `(name, R)` with `R` the integer
unit-cell coordinates; the two forms can be mixed. `Operator(full_hamiltonian)` goes back.

This is a conversion between two symbolic forms, not a change of
representation: the mean-field decoupling happens afterwards, in
`HFB.HFBHamiltonian`.
"""
function HFBPkg.Spec.FullHamiltonian(
    op::Operator{L, S},
    uc::UnitCell{<:Any, O};
    orbital=_default_orbital(uc),
    atol::Real=0,
) where {L, S, O}
    nop = QOA.normal_order(_located(op, uc, orbital))
    ham = FullHamiltonian(uc)
    seen = Set{Vector{Generator{Tuple{Int, NTuple{dimension(uc), Int}}}}}()
    for (key, v) in QOA.sortedterms(nop)
        abs(v) <= atol && continue
        key in seen && continue
        n = length(key)
        ncreate = count(g -> g.kind == CREATION, key)
        if n == 0
            throw(ArgumentError("constant term $v has no place in a FullHamiltonian; subtract it first"))
        elseif n == 2 && ncreate != 1
            # anomalous term  v c†(a) c†(b)  or its conjugate  v c(b) c(a)
            ckey = _conjugate_amplitude(nop, key, v, atol)
            if ncreate == 0
                (key, ckey, v) = (ckey, key, conj(v))
            end
            push!(seen, key); push!(seen, ckey)
            ((i, Ri), (j, Rj)) = [(g.label[1], collect(Int, g.label[2])) for g in key]
            addpairing!(ham, Pairing(v, i, j, Ri, Rj); tol=0)
            continue
        elseif !(n in (2, 4)) || 2 * ncreate != n
            throw(ArgumentError(
                "only two-operator terms and number-conserving four-operator terms " *
                "fit in a FullHamiltonian; got a term with $ncreate creation and " *
                "$(n - ncreate) annihilation operators"
            ))
        end
        ckey = _conjugate_amplitude(nop, key, v, atol)
        push!(seen, ckey)
        sites = [(g.label[1], collect(Int, g.label[2])) for g in key]
        if n == 2
            ((i, Ri), (j, Rj)) = sites
            if ckey == key
                addhopping!(ham, HoppingDiagonal(real(v), i, Ri); tol=0)
            else
                addhopping!(ham, HoppingOffdiagonal(v, i, j, Ri, Rj); tol=0)
            end
        else
            # normal order is  v c†(a) c†(b) c(c) c(d),
            # and InteractionOffdiagonal(U, i, j, k, l) is  U c†(i) c†(j) c(l) c(k)
            ((i, Ri), (j, Rj), (l, Rl), (k, Rk)) = sites
            if ckey == key
                addinteraction!(ham, InteractionDiagonal(real(v), i, j, Ri, Rj); tol=0)
            else
                addinteraction!(ham, InteractionOffdiagonal(v, i, j, k, l, Ri, Rj, Rk, Rl); tol=0)
            end
        end
    end
    return ham
end

"""
    Operator(hamiltonian::FullHamiltonian; species=fermion(:c))

The terms of `hamiltonian` (one unit cell's worth, Hermitian conjugates
written out) as a symbolic operator with labels `(orbital_name, R)`.
"""
function QOA.Operator(ham::FullHamiltonian{O}; species::Species=QOA.fermion(:c)) where {O}
    uc = ham.unitcell
    D = dimension(uc)
    L = Tuple{O, NTuple{D, Int}}
    lab(i, R) = (getorbitalname(uc, i), NTuple{D, Int}(R))::L
    cd(i, R) = Operator{L, ComplexF64}(QOA.creation(species, lab(i, R)))
    c(i, R) = Operator{L, ComplexF64}(QOA.annihilation(species, lab(i, R)))
    out = zero(Operator{L, ComplexF64})
    for t in ham.hoppings_diagonal
        QOA.add!(out, cd(t.i, t.Ri) * c(t.i, t.Ri), t.amplitude)
    end
    for t in ham.hoppings_offdiagonal
        x = t.amplitude * cd(t.i, t.Ri) * c(t.j, t.Rj)
        QOA.add!(out, x); QOA.add!(out, x')
    end
    for t in ham.pairings
        x = t.amplitude * cd(t.i, t.Ri) * cd(t.j, t.Rj)
        QOA.add!(out, x); QOA.add!(out, x')
    end
    for t in ham.interactions_diagonal
        QOA.add!(out, cd(t.i, t.Ri) * cd(t.j, t.Rj) * c(t.j, t.Rj) * c(t.i, t.Ri), t.amplitude)
    end
    for t in ham.interactions_offdiagonal
        x = t.amplitude * cd(t.i, t.Ri) * cd(t.j, t.Rj) * c(t.l, t.Rl) * c(t.k, t.Rk)
        QOA.add!(out, x); QOA.add!(out, x')
    end
    return out
end

end # module
