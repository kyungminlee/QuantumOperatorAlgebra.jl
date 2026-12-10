export Statistics, Species
export fermion, boson, spin, majorana
export isfermion, isboson, isspin, ismajorana

"""
    Statistics

Which algebra the generators of a species obey: `FERMION` (canonical
anticommutation), `BOSON` (canonical commutation), `SPIN` (su(2)), or
`MAJORANA` (self-adjoint, `γ² = 1`, anticommuting).
"""
@enum Statistics FERMION BOSON SPIN MAJORANA

"""
    Species(name, statistics)

A named family of operators. Usually made with [`fermion`](@ref),
[`boson`](@ref), [`spin`](@ref), or [`majorana`](@ref).

A species is callable and returns operators:

    c = fermion(:c);  c(1)        # annihilation operator on mode 1
                      c(1)'       # creation operator on mode 1
    S = spin(:S);     S(1, :z)    # Sᶻ on site 1; also :+, :-, :x, :y
    γ = majorana(:γ); γ(1)        # self-adjoint, γ(1)^2 == 1 after normal_order
"""
struct Species
    name::Symbol
    statistics::Statistics
    twice_spin::Int
    function Species(name::Symbol, statistics::Statistics, twice_spin::Integer=0)
        twice_spin >= 0 || throw(ArgumentError("spin magnitude must be nonnegative"))
        if twice_spin != 0 && statistics != SPIN
            throw(ArgumentError("only a spin species has a magnitude"))
        end
        return new(name, statistics, twice_spin)
    end
end

"    fermion(name)\n\nA fermionic species. All fermionic generators anticommute, across species too."
fermion(name::Symbol) = Species(name, FERMION)
"    boson(name)\n\nA bosonic species, without any occupation cutoff."
boson(name::Symbol) = Species(name, BOSON)

"""
    spin(name; magnitude=nothing)

A spin species. Without `magnitude` only the su(2) commutation relations
are used, so the algebra is valid for every S. With `magnitude = 1//2` the
relations special to spin one half (`(S⁺)² = 0`, `(Sᶻ)² = 1/4`,
`S⁻S⁺ = 1/2 - Sᶻ`, ...) are applied by [`normal_order`](@ref) as well, which
makes `{1, S⁻, Sᶻ, S⁺}` a basis on every site. Any other magnitude is
recorded and checked by [`lower`](@ref) but adds no relations.

Species with different magnitudes are different species.
"""
function spin(name::Symbol; magnitude::Union{Nothing, Real}=nothing)
    magnitude === nothing && return Species(name, SPIN, 0)
    twice = 2 * magnitude
    (isinteger(twice) && twice > 0) || throw(ArgumentError("spin magnitude must be a positive multiple of 1/2"))
    return Species(name, SPIN, Int(twice))
end

"""
    majorana(name)

A species of Majorana operators: `γ(i)' == γ(i)`, `γ(i)^2 = 1`, and
different Majorana generators anticommute with each other and with every
fermion generator.
"""
majorana(name::Symbol) = Species(name, MAJORANA)

"    isfermion(x)\n\nWhether a species or generator is fermionic (complex fermion; see [`ismajorana`](@ref))."
isfermion(s::Species) = s.statistics == FERMION
"    isboson(x)\n\nWhether a species or generator is bosonic."
isboson(s::Species) = s.statistics == BOSON
"    isspin(x)\n\nWhether a species or generator is a spin."
isspin(s::Species) = s.statistics == SPIN
"    ismajorana(x)\n\nWhether a species or generator is a Majorana operator."
ismajorana(s::Species) = s.statistics == MAJORANA

# Anticommuting statistics: complex fermions and Majorana operators.
_isfermionic(s::Species) = s.statistics == FERMION || s.statistics == MAJORANA

function Base.hash(s::Species, h::UInt)
    return hash(s.twice_spin, hash(s.name, hash(Int(s.statistics), hash(:Species, h))))
end
function Base.isless(a::Species, b::Species)
    return (a.statistics, a.name, a.twice_spin) < (b.statistics, b.name, b.twice_spin)
end
function Base.show(io::IO, s::Species)
    print(io, lowercase(string(s.statistics)), "(:", s.name)
    s.twice_spin != 0 && print(io, "; magnitude=", s.twice_spin // 2)
    print(io, ")")
end
