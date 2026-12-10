module QuantumOperatorAlgebraParticleExt

using QuantumOperatorAlgebra
using QuantumOperatorAlgebra: Generator, Species, Operator
using QuantumOperatorAlgebra: CREATION, ANNIHILATION, LOWERING, ZCOMPONENT, RAISING
import QuantumHamiltonianParticle as QHP
using QuantumHamiltonianParticle: ParticleHilbertSpace
using QuantumHamiltonianParticle: ParticleProjectorUnitOperator, ParticleProjectorSumOperator

const QOA = QuantumOperatorAlgebra

_default_site(::Species, label::Integer) = Int(label)
function _default_site(s::Species, label)
    throw(ArgumentError(
        "label $(repr(label)) of species $(s.name) is not an integer; " *
        "pass `site = (species, label) -> site_index`"
    ))
end

# `QHP.findspeciesindex` has no method for `Spin`, so look the name up directly.
function _species_index(::Type{PS}, name::Symbol) where {PS}
    for i in 1:QHP.numspecies(PS)
        QHP.getspecies(PS, i).parameters[1] === name && return i
    end
    return -1
end

# Bit-level form of one generator: a list of projector units.
function _lower_generator(
    g::Generator,
    hs::ParticleHilbertSpace{PS, BR, QN},
    site,
    ::Type{T},
) where {PS, BR, QN, T}
    U = ParticleProjectorUnitOperator{BR, T}
    iptl = _species_index(PS, g.species.name)
    iptl > 0 || throw(ArgumentError("species $(g.species.name) is not in the Hilbert space"))
    particle = QHP.getspecies(PS, iptl)
    matches = (
        (QOA.isfermion(g.species) && QHP.isfermion(particle)) ||
        (QOA.isboson(g.species) && QHP.isboson(particle)) ||
        (QOA.isspin(g.species) && QHP.isspin(particle))
    )
    matches || throw(ArgumentError(
        "species $(g.species.name) is a $(g.species.statistics) here but $(particle) in the Hilbert space"
    ))
    isite = site(g.species, g.label)::Integer
    1 <= isite <= QHP.numsites(hs) || throw(ArgumentError(
        "label $(repr(g.label)) maps to site $isite, outside 1:$(QHP.numsites(hs))"
    ))

    off = hs.bitoffsets[iptl, isite]
    bm = hs.bitmasks[iptl, isite]
    M = QHP.maxoccupancy(particle)
    at(n) = BR(n) << off
    z = zero(BR)

    if QOA.isfermion(g.species)
        # Jordan-Wigner string in (species, site) order: the same species on
        # earlier sites, and every site of earlier fermion species.
        pbm = hs.parity_bitmasks[iptl, isite]
        for j in 1:(iptl-1)
            QHP.isfermion(QHP.getspecies(PS, j)) && (pbm |= hs.bitmasks[j, end])
        end
        if g.kind == CREATION
            return U[U(bm, at(1), z, pbm, one(T))]
        else
            return U[U(bm, z, at(1), pbm, one(T))]
        end
    elseif QOA.isboson(g.species)
        # truncated at M: b†|M> = 0
        if g.kind == CREATION
            return U[U(bm, at(n+1), at(n), z, T(sqrt(n+1))) for n in 0:(M-1)]
        else
            return U[U(bm, at(n), at(n+1), z, T(sqrt(n+1))) for n in 0:(M-1)]
        end
    else
        # spin S = M/2 stored as n = S - m, so S⁻ raises n.
        if g.kind == LOWERING
            return U[U(bm, at(n+1), at(n), z, T(sqrt((n+1)*(M-n)))) for n in 0:(M-1)]
        elseif g.kind == RAISING
            return U[U(bm, at(n), at(n+1), z, T(sqrt((n+1)*(M-n)))) for n in 0:(M-1)]
        else
            return U[U(bm, at(n), at(n), z, T(M/2 - n)) for n in 0:M]
        end
    end
end

function QOA.lower(
    op::Operator{L, S},
    hs::ParticleHilbertSpace{PS, BR, QN};
    site=_default_site,
    atol::Real=0,
) where {L, S, PS, BR, QN}
    T = promote_type(S, Float64)
    U = ParticleProjectorUnitOperator{BR, T}
    cache = Dict{Generator{L}, Vector{U}}()
    acc = Dict{NTuple{4, BR}, T}()
    for (factors, coeff) in QOA.terms(op)
        partial = U[U(T(coeff))]
        for g in factors
            units = get!(() -> _lower_generator(g, hs, site, T), cache, g)
            next = U[]
            for a in partial, b in units
                ab = a * b
                iszero(ab) || push!(next, ab)
            end
            partial = next
            isempty(partial) && break
        end
        for u in partial
            key = (u.bitmask, u.bitrow, u.bitcol, u.parity_bitmask)
            acc[key] = get(acc, key, zero(T)) + u.amplitude
        end
    end
    out = U[U(k..., v) for (k, v) in acc if abs(v) > atol]
    sort!(out; by=u -> (u.bitmask, u.bitrow, u.bitcol, u.parity_bitmask))
    return ParticleProjectorSumOperator(out)
end

end # module
