export map_modes, transform, isinvariantunder, symmetrize, majorana_to_fermion

# Build an operator from (factors, coefficient) items whose label type is
# only known after the fact.
function _collect(items, ::Type{L}, ::Type{S}) where {L, S}
    L2 = mapreduce(x -> mapreduce(g -> typeof(g.label), typejoin, x[1]; init=Union{}), typejoin, items; init=Union{})
    L2 = L2 === Union{} ? L : L2
    out = Dict{Vector{Generator{L2}}, S}()
    for (fs, c) in items
        _add!(out, convert(Vector{Generator{L2}}, fs), c)
    end
    return Operator{L2, S}(out)
end

function _moved(image, g::Generator)
    (s2, l2) = image[(g.species, g.label)]
    return Generator(s2, g.kind, l2)
end

"""
    map_modes(f, op)

Move every mode: a generator on `(species, label)` goes to the same kind of
generator on `f(species, label) -> (species, label)`. Unlike
[`map_labels`](@ref) the species may change (a spin flip `c↑ ↔ c↓` written
with two species, a layer exchange), but its statistics must not, and
distinct modes of `op` must stay distinct, so that the map is an algebra
automorphism.
"""
function map_modes(f, op::Operator{L, S}) where {L, S}
    image = Dict{Any, Any}()
    seen = Dict{Any, Any}()
    for m in labels(op)
        (s2, l2) = f(m[1], m[2])
        s2 isa Species || throw(ArgumentError("map_modes: f must return (species, label)"))
        if s2.statistics != m[1].statistics || s2.twice_spin != m[1].twice_spin
            throw(ArgumentError("map_modes: $(m[1]) cannot be mapped to $s2"))
        end
        key = (s2, l2)
        if haskey(seen, key)
            throw(ArgumentError("map_modes: modes $(seen[key]) and $m are both mapped to $key"))
        end
        seen[key] = m
        image[m] = key
    end
    items = map(collect(op.terms)) do (fs, c)
        (Generator[_moved(image, g) for g in fs], c)
    end
    return _collect(items, L, S)
end

"""
    transform(f, op; antilinear=false)

Apply the algebra homomorphism fixed by its action on the generators.
`f(g)` is called only for annihilation, Majorana, S⁺, and Sᶻ generators and
returns an operator (a generator or a number will do); the images of creation and S⁻ generators
are the adjoints of those, so `transform(f, op')` equals
`transform(f, op)'`. The image of Sᶻ or of a Majorana generator must be
Hermitian (checked).

The map acts on products as written. It is a map of the algebra, taking
equivalent operators to equivalent operators, only when the images obey
the same relations as the generators (canonical transformations: unitary
mixing, Bogoliubov, particle-hole, spin rotations); `f(c) = 2c` does not.
This is not checked.

With `antilinear=true` the coefficients are complex conjugated as well,
which is how time reversal and other antiunitary symmetries act.

Particle-hole conjugation is `transform(g -> g', op)` on
fermions; a spin rotation by π about x is `S⁺ → S⁻`, `Sᶻ → -Sᶻ`.
"""
function transform(f, op::Operator; antilinear::Bool=false)
    cache = Dict{Any, Any}()
    function image(g::Generator)
        return get!(cache, g) do
            (g.kind == CREATION || g.kind == LOWERING) && return adjoint(image(adjoint(g)))
            img = f(g)
            img isa Generator && (img = Operator(img))
            if (g.kind == ZCOMPONENT || g.kind == GAMMA) && img isa Operator && !isequivalent(img, img'; rtol=sqrt(eps(Float64)))
                throw(ArgumentError("transform: the image of the self-adjoint generator $g must be Hermitian"))
            end
            img
        end
    end
    return substitute(image, antilinear ? conj(op) : op)
end

"""
    isinvariantunder(action, op; atol=0, rtol=0)

Whether `action(op)` equals `op` as an operator, as decided by
[`isequivalent`](@ref). `action` is any function from operators to
operators, for instance `op -> map_labels(translate, op)`.
"""
isinvariantunder(action, op::Operator; kwargs...) = isequivalent(action(op), op; kwargs...)

_integerlike(::Type{S}) where {S} = S <: Union{Integer, Complex{<:Integer}}

"""
    symmetrize(actions, op; characters=nothing)

Project `op` onto an irreducible representation of the group whose elements
act as `actions` (a collection of functions from operators to operators,
the identity included): `Σ_g conj(χ_g) g(op) / |G|`. Without `characters`
this is the group average, which is invariant under every action.
"""
function symmetrize(actions, op::Operator; characters=nothing)
    n = length(actions)
    n > 0 || throw(ArgumentError("symmetrize needs at least one action"))
    if characters !== nothing && length(characters) != n
        throw(ArgumentError("need one character per action"))
    end
    acc = nothing
    for (i, action) in enumerate(actions)
        img = action(op)
        characters === nothing || (img = conj(characters[i]) * img)
        acc = acc === nothing ? img : acc + img
    end
    return _integerlike(typeof(acc).parameters[2]) ? acc // n : acc / n
end

"""
    majorana_to_fermion(op, pairing)

Rewrite Majorana generators in terms of complex fermions.
`pairing(species, label)` returns `(fermion_species, fermion_label, which)`
with `which` equal to 1 or 2: the first Majorana of a fermion mode `c` is
`c + c†`, the second is `-i (c - c†)`. Other generators are left alone.
Two Majorana modes must not be given the same `(fermion mode, which)`, and
the fermion modes must not already occur in `op`.
"""
function majorana_to_fermion(op::Operator, pairing)
    used = Dict{Any, Any}()
    for m in labels(op)
        ismajorana(m[1]) && continue
        for m2 in labels(op)
            ismajorana(m2[1]) || continue
            t = pairing(m2[1], m2[2])
            (t[1], t[2]) == (m[1], m[2]) && throw(ArgumentError(
                "majorana_to_fermion: the fermion mode $((t[1], t[2])) already occurs in the operator"))
        end
    end
    function image(g::Generator)
        ismajorana(g) || return Operator(g)
        (fs, fl, which) = pairing(g.species, g.label)
        (fs isa Species && isfermion(fs)) || throw(ArgumentError("majorana_to_fermion: pairing must return a fermion species"))
        which in (1, 2) || throw(ArgumentError("majorana_to_fermion: the third element must be 1 or 2"))
        prev = get!(used, (fs, fl, which), (g.species, g.label))
        if prev != (g.species, g.label)
            throw(ArgumentError("majorana_to_fermion: $prev and $((g.species, g.label)) are both mapped to $((fs, fl, which))"))
        end
        c = annihilation(fs, fl)
        return which == 1 ? c + c' : -im * (c - c')
    end
    return substitute(image, op)
end
