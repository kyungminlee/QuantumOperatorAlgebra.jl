module QuantumOperatorAlgebraParticleExt

using QuantumOperatorAlgebra
using QuantumOperatorAlgebra: Generator, Species, Operator
using QuantumOperatorAlgebra: CREATION, ANNIHILATION, LOWERING, ZCOMPONENT, RAISING, GAMMA
import QuantumHamiltonianParticle as QHP
using QuantumHamiltonianParticle: ParticleHilbertSpace
using QuantumHamiltonianParticle: ParticleProjectorUnitOperator, ParticleProjectorSumOperator

const QOA = QuantumOperatorAlgebra

_default_site(::Species, label::Integer) = Int(label)
function _default_site(s::Species, label)
    throw(ArgumentError(
        "label $(repr(label)) of species $(s.name) is not an integer; " *
        "pass `site = (species, label) -> site_index` or `mode = (species, label) -> (particle, site_index)`"
    ))
end

# `QHP.findspeciesindex` has no method for `Spin`, so look the name up directly.
function _species_index(::Type{PS}, name::Symbol) where {PS}
    for i in 1:QHP.numspecies(PS)
        QHP.getspecies(PS, i).parameters[1] === name && return i
    end
    return -1
end

# Where a symbolic mode lives: (particle index, site index).
function _place(g::Generator, hs::ParticleHilbertSpace{PS, BR, QN}, mode) where {PS, BR, QN}
    (name, isite) = mode(g.species, g.label)
    name isa Symbol || throw(ArgumentError("`mode` must return (particle_name::Symbol, site_index); got $(repr(name))"))
    isite isa Integer || throw(ArgumentError("label $(repr(g.label)) maps to the non-integer site $(repr(isite))"))
    iptl = _species_index(PS, name)
    iptl > 0 || throw(ArgumentError("particle $name is not in the Hilbert space"))
    particle = QHP.getspecies(PS, iptl)
    matches = (
        (QOA.isfermion(g.species) && QHP.isfermion(particle)) ||
        (QOA.isboson(g.species) && QHP.isboson(particle)) ||
        (QOA.isspin(g.species) && QHP.isspin(particle))
    )
    matches || throw(ArgumentError(
        "species $(g.species.name) is a $(g.species.statistics) here but $(particle) in the Hilbert space"
    ))
    1 <= isite <= QHP.numsites(hs) || throw(ArgumentError(
        "label $(repr(g.label)) maps to site $isite, outside 1:$(QHP.numsites(hs))"
    ))
    return (iptl, Int(isite))
end

# Bit-level form of one generator: a list of projector units.
function _lower_generator(
    g::Generator,
    hs::ParticleHilbertSpace{PS, BR, QN},
    iptl::Int,
    isite::Int,
    fermion_sign::Symbol,
    ::Type{T},
) where {PS, BR, QN, T}
    U = ParticleProjectorUnitOperator{BR, T}
    particle = QHP.getspecies(PS, iptl)
    off = hs.bitoffsets[iptl, isite]
    bm = hs.bitmasks[iptl, isite]
    M = QHP.maxoccupancy(particle)
    # largest occupation of this particle among the states of the site
    Msite = maximum(QHP.get_occupancy(PS, iptl, st.occupancy_binary) for st in hs.sites[isite].states)
    (hs.bitwidths[iptl, isite] == 0 || Msite == 0) && throw(ArgumentError(
        "generator $g lands on site $isite, which cannot hold the particle $(particle.parameters[1])"
    ))
    at(n) = BR(n) << off
    z = zero(BR)

    if QOA.isfermion(g.species)
        pbm = hs.parity_bitmasks[iptl, isite]
        if fermion_sign === :global
            # Jordan-Wigner string in (particle, site) order: also every site
            # of the earlier fermionic particles.
            for j in 1:(iptl-1)
                QHP.isfermion(QHP.getspecies(PS, j)) && (pbm |= hs.bitmasks[j, end])
            end
        end
        if g.kind == CREATION
            return U[U(bm, at(1), z, pbm, one(T))]
        else
            return U[U(bm, z, at(1), pbm, one(T))]
        end
    elseif QOA.isboson(g.species)
        # truncated at the cutoff of the site: b†|max> = 0
        top = min(M, Msite)
        if g.kind == CREATION
            return U[U(bm, at(n+1), at(n), z, T(sqrt(n+1))) for n in 0:(top-1)]
        else
            return U[U(bm, at(n), at(n+1), z, T(sqrt(n+1))) for n in 0:(top-1)]
        end
    else
        ts = g.species.twice_spin
        (ts == 0 || ts == M) || throw(ArgumentError(
            "species $(g.species.name) has spin $(ts // 2) but the Hilbert space has spin $(M // 2)"
        ))
        Msite == M || throw(ArgumentError(
            "site $isite holds only $(Msite + 1) of the $(M + 1) states of the spin $(particle.parameters[1])"
        ))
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
    site=nothing,
    mode=nothing,
    fermion_sign::Symbol=:global,
    eltype::Union{Nothing, Type}=nothing,
    atol::Real=0,
) where {L, S, PS, BR, QN}
    (site !== nothing && mode !== nothing) && throw(ArgumentError("give `site` or `mode`, not both"))
    fermion_sign in (:global, :species) || throw(ArgumentError("fermion_sign must be :global or :species"))
    place = if mode !== nothing
        mode
    else
        f = site === nothing ? _default_site : site
        (s, l) -> (s.name, f(s, l))
    end
    T = if eltype !== nothing
        eltype
    elseif all(isreal, values(QOA.terms(op)))
        promote_type(real(S), Float64)
    else
        promote_type(S, ComplexF64)
    end
    U = ParticleProjectorUnitOperator{BR, T}

    # place every mode once, and make sure no two share a slot
    slots = Dict{Tuple{Species, L}, Tuple{Int, Int}}()
    owner = Dict{Tuple{Int, Int}, Tuple{Species, L}}()
    for (factors, _) in QOA.terms(op), g in factors
        g.kind == GAMMA && throw(ArgumentError(
            "the Majorana generator $g has no occupation-number form; rewrite it with majorana_to_fermion first"
        ))
        m = (g.species, g.label)
        haskey(slots, m) && continue
        slot = _place(g, hs, place)
        prev = get!(owner, slot, m)
        prev == m || throw(ArgumentError(
            "modes $(prev[1].name)($(repr(prev[2]))) and $(m[1].name)($(repr(m[2]))) both map to " *
            "particle $(QHP.getspecies(PS, slot[1]).parameters[1]) on site $(slot[2])"
        ))
        slots[m] = slot
    end

    cache = Dict{Generator{L}, Vector{U}}()
    acc = Dict{NTuple{4, BR}, T}()
    for (factors, coeff) in QOA.sortedterms(op)
        partial = U[U(convert(T, coeff))]
        for g in factors
            units = get!(cache, g) do
                (iptl, isite) = slots[(g.species, g.label)]
                _lower_generator(g, hs, iptl, isite, fermion_sign, T)
            end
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
