export Statistics, Species
export fermion, boson, spin
export isfermion, isboson, isspin

"""
    Statistics

Which algebra the generators of a species obey: `FERMION` (canonical
anticommutation), `BOSON` (canonical commutation), or `SPIN` (su(2)).
"""
@enum Statistics FERMION BOSON SPIN

"""
    Species(name, statistics)

A named family of operators. Usually made with [`fermion`](@ref),
[`boson`](@ref), or [`spin`](@ref).

A species is callable and returns operators:

    c = fermion(:c);  c(1)        # annihilation operator on mode 1
                      c(1)'       # creation operator on mode 1
    S = spin(:S);     S(1, :z)    # Sᶻ on site 1; also :+, :-, :x, :y
"""
struct Species
    name::Symbol
    statistics::Statistics
end

"    fermion(name)\n\nA fermionic species. All fermionic generators anticommute, across species too."
fermion(name::Symbol) = Species(name, FERMION)
"    boson(name)\n\nA bosonic species, without any occupation cutoff."
boson(name::Symbol) = Species(name, BOSON)
"    spin(name)\n\nA spin species. The magnitude S is not part of the algebra."
spin(name::Symbol) = Species(name, SPIN)

isfermion(s::Species) = s.statistics == FERMION
isboson(s::Species) = s.statistics == BOSON
isspin(s::Species) = s.statistics == SPIN

Base.isless(a::Species, b::Species) = (a.statistics, a.name) < (b.statistics, b.name)
Base.show(io::IO, s::Species) = print(io, lowercase(string(s.statistics)), "(:", s.name, ")")
