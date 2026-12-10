export GeneratorKind, Generator

"""
    GeneratorKind

`CREATION` and `ANNIHILATION` for fermions and bosons;
`LOWERING` (S⁻), `ZCOMPONENT` (Sᶻ), and `RAISING` (S⁺) for spins.
"""
@enum GeneratorKind CREATION ANNIHILATION LOWERING ZCOMPONENT RAISING

"""
    Generator{L}(species, kind, label)

One elementary operator: a `kind` of `species` on the mode named `label`.
The label can be anything that supports `==`, `hash`, and `isless`
(a site index, `(orbital, R)`, `(k, σ)`, ...).
"""
struct Generator{L}
    species::Species
    kind::GeneratorKind
    label::L
    function Generator{L}(species::Species, kind::GeneratorKind, label) where {L}
        if isspin(species) != (kind in (LOWERING, ZCOMPONENT, RAISING))
            throw(ArgumentError("$kind is not a generator of $species"))
        end
        return new{L}(species, kind, label)
    end
end

Generator(species::Species, kind::GeneratorKind, label::L) where {L} = Generator{L}(species, kind, label)
Generator{L}(g::Generator) where {L} = Generator{L}(g.species, g.kind, g.label)
Base.convert(::Type{Generator{L}}, g::Generator) where {L} = Generator{L}(g)
Base.convert(::Type{Generator{L}}, g::Generator{L}) where {L} = g

function Base.:(==)(a::Generator, b::Generator)
    return a.species == b.species && a.kind == b.kind && isequal(a.label, b.label)
end
Base.isequal(a::Generator, b::Generator) = a == b
Base.hash(g::Generator, h::UInt) = hash(g.label, hash(g.kind, hash(g.species, hash(:Generator, h))))

isfermion(g::Generator) = isfermion(g.species)
isboson(g::Generator) = isboson(g.species)
isspin(g::Generator) = isspin(g.species)

"Whether two generators act on the same mode (same species and label)."
samemode(a::Generator, b::Generator) = a.species == b.species && isequal(a.label, b.label)

function Base.adjoint(g::Generator{L}) where {L}
    k = g.kind
    kd = k == CREATION ? ANNIHILATION :
         k == ANNIHILATION ? CREATION :
         k == LOWERING ? RAISING :
         k == RAISING ? LOWERING : ZCOMPONENT
    return Generator{L}(g.species, kd, g.label)
end
