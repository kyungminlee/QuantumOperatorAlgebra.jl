export Operator
export creation, annihilation, occupation, spinop
export terms, labels, degree
export map_labels, substitute, prune
export commutator, anticommutator

"""
    Operator{L, S}

A sum of products of [`Generator`](@ref)s with coefficients of type `S`.
Products are stored in the order written; nothing is reordered until
[`normal_order`](@ref) is called. The empty product is the identity.
"""
struct Operator{L, S<:Number}
    terms::Dict{Vector{Generator{L}}, S}
    function Operator{L, S}(terms::Dict{Vector{Generator{L}}, S}) where {L, S<:Number}
        return new{L, S}(filter!(p -> !iszero(p.second), terms))
    end
end

Operator{L, S}() where {L, S} = Operator{L, S}(Dict{Vector{Generator{L}}, S}())
Operator(g::Generator{L}) where {L} = Operator{L, Int}(Dict([g] => 1))
Operator{L, S}(g::Generator) where {L, S} = Operator{L, S}(Dict([Generator{L}(g)] => one(S)))
function Operator{L, S}(x::Number) where {L, S}
    return Operator{L, S}(Dict(Generator{L}[] => convert(S, x)))
end
function Operator{L, S}(op::Operator) where {L, S}
    out = Dict{Vector{Generator{L}}, S}()
    for (fs, c) in op.terms
        out[convert(Vector{Generator{L}}, fs)] = convert(S, c)
    end
    return Operator{L, S}(out)
end
Base.convert(::Type{Operator{L, S}}, op::Operator) where {L, S} = Operator{L, S}(op)
Base.convert(::Type{Operator{L, S}}, op::Operator{L, S}) where {L, S} = op

# --- construction ---

"    creation(species, label)\n\nCreation operator of a fermion or boson species."
creation(s::Species, label) = Operator(Generator(s, CREATION, label))
"    annihilation(species, label)\n\nAnnihilation operator of a fermion or boson species."
annihilation(s::Species, label) = Operator(Generator(s, ANNIHILATION, label))
"    occupation(species, label)\n\nNumber operator, creation times annihilation."
occupation(s::Species, label) = creation(s, label) * annihilation(s, label)

"""
    spinop(species, label, component)

Spin operator; `component` is one of `:+`, `:-`, `:z`, `:x`, `:y`.
`:x` and `:y` expand to `(S⁺ + S⁻)/2` and `(S⁺ - S⁻)/(2i)` with rational coefficients.
"""
function spinop(s::Species, label, component::Symbol)
    if component == :+
        return Operator(Generator(s, RAISING, label))
    elseif component == :-
        return Operator(Generator(s, LOWERING, label))
    elseif component == :z
        return Operator(Generator(s, ZCOMPONENT, label))
    elseif component == :x
        return (spinop(s, label, :+) + spinop(s, label, :-)) * (1//2)
    elseif component == :y
        return (spinop(s, label, :+) - spinop(s, label, :-)) * (-im//2)
    else
        throw(ArgumentError("spin component $(repr(component)) not supported"))
    end
end

function (s::Species)(label)
    isspin(s) && throw(ArgumentError("a spin operator needs a component: $(s.name)(label, :z)"))
    return annihilation(s, label)
end
(s::Species)(label, component::Symbol) = spinop(s, label, component)

# --- queries ---

"    terms(op)\n\nIterate over `factors => coefficient` pairs."
terms(op::Operator) = op.terms

Base.length(op::Operator) = length(op.terms)
Base.iszero(op::Operator) = isempty(op.terms)
Base.zero(::Type{Operator{L, S}}) where {L, S} = Operator{L, S}()
Base.zero(op::Operator) = zero(typeof(op))
Base.one(::Type{Operator{L, S}}) where {L, S} = Operator{L, S}(one(S))
Base.one(op::Operator) = one(typeof(op))
Base.copy(op::Operator{L, S}) where {L, S} = Operator{L, S}(copy(op.terms))

"    degree(op)\n\nLargest number of generators in any term (0 for a scalar or zero)."
degree(op::Operator) = maximum(length, keys(op.terms); init=0)

"    labels(op)\n\nSet of `(species, label)` modes appearing in `op`."
labels(op::Operator) = Set((g.species, g.label) for fs in keys(op.terms) for g in fs)

Base.:(==)(a::Operator, b::Operator) = a.terms == b.terms
Base.hash(op::Operator, h::UInt) = hash(op.terms, hash(:Operator, h))

function Base.isapprox(a::Operator, b::Operator; atol::Real=0, rtol::Real=sqrt(eps(Float64)))
    d = a - b
    nd = sqrt(sum(abs2, values(d.terms); init=0.0))
    na = sqrt(sum(abs2, values(a.terms); init=0.0))
    nb = sqrt(sum(abs2, values(b.terms); init=0.0))
    return nd <= max(atol, rtol * max(na, nb))
end

# --- linear structure ---

_join(::Type{Operator{L1, S1}}, ::Type{Operator{L2, S2}}) where {L1, S1, L2, S2} =
    Operator{typejoin(L1, L2), promote_type(S1, S2)}

function _add!(out::Dict{K, S}, key::K, value) where {K, S}
    v = get(out, key, zero(S)) + value
    if iszero(v)
        delete!(out, key)
    else
        out[key] = v
    end
    return out
end

function _axpy(a::Operator, b::Operator, sign::Int)
    T = _join(typeof(a), typeof(b))
    out = copy(T(a).terms)
    for (fs, c) in T(b).terms
        _add!(out, fs, sign * c)
    end
    return T(out)
end

Base.:+(a::Operator) = a
Base.:-(a::Operator{L, S}) where {L, S} = Operator{L, S}(Dict(fs => -c for (fs, c) in a.terms))
Base.:+(a::Operator, b::Operator) = _axpy(a, b, 1)
Base.:-(a::Operator, b::Operator) = _axpy(a, b, -1)

function _scale(a::Operator{L, S}, x::Number, op) where {L, S}
    T = typeof(op(one(S), x))
    return Operator{L, T}(Dict{Vector{Generator{L}}, T}(fs => op(c, x) for (fs, c) in a.terms))
end
Base.:*(a::Operator, x::Number) = _scale(a, x, *)
Base.:*(x::Number, a::Operator) = _scale(a, x, (c, y) -> y * c)
Base.:/(a::Operator, x::Number) = _scale(a, x, /)
Base.://(a::Operator, x::Number) = _scale(a, x, //)

_lift(a::Operator{L, S}, x::Number) where {L, S} = Operator{L, promote_type(S, typeof(x))}(x)
Base.:+(a::Operator, x::Number) = a + _lift(a, x)
Base.:+(x::Number, a::Operator) = _lift(a, x) + a
Base.:-(a::Operator, x::Number) = a - _lift(a, x)
Base.:-(x::Number, a::Operator) = _lift(a, x) - a
Base.:+(a::Operator, x::UniformScaling) = a + x.λ
Base.:+(x::UniformScaling, a::Operator) = x.λ + a
Base.:-(a::Operator, x::UniformScaling) = a - x.λ
Base.:-(x::UniformScaling, a::Operator) = x.λ - a

# --- product ---

function Base.:*(a::Operator, b::Operator)
    T = _join(typeof(a), typeof(b))
    (a2, b2) = (T(a), T(b))
    out = empty(a2.terms)
    for (fa, ca) in a2.terms, (fb, cb) in b2.terms
        _add!(out, vcat(fa, fb), ca * cb)
    end
    return T(out)
end

Base.:^(a::Operator, n::Integer) = Base.power_by_squaring(a, n)

function Base.adjoint(a::Operator{L, S}) where {L, S}
    out = empty(a.terms)
    for (fs, c) in a.terms
        _add!(out, Generator{L}[adjoint(g) for g in Iterators.reverse(fs)], conj(c))
    end
    return Operator{L, S}(out)
end

Base.conj(a::Operator{L, S}) where {L, S} = Operator{L, S}(Dict(fs => conj(c) for (fs, c) in a.terms))

"    commutator(a, b) = a*b - b*a"
commutator(a::Operator, b::Operator) = a * b - b * a
"    anticommutator(a, b) = a*b + b*a"
anticommutator(a::Operator, b::Operator) = a * b + b * a

# --- maps ---

"""
    map_labels(f, op)

Relabel every mode: each generator on `label` moves to `f(species, label)`.
This is how site permutations and lattice translations act.
"""
function map_labels(f, op::Operator{L, S}) where {L, S}
    mapped = [(Generator[Generator(g.species, g.kind, f(g.species, g.label)) for g in fs], c) for (fs, c) in op.terms]
    L2 = mapreduce(x -> mapreduce(g -> typeof(g.label), typejoin, x[1]; init=Union{}), typejoin, mapped; init=Union{})
    L2 = L2 === Union{} ? L : L2
    out = Dict{Vector{Generator{L2}}, S}()
    for (fs, c) in mapped
        _add!(out, convert(Vector{Generator{L2}}, fs), c)
    end
    return Operator{L2, S}(out)
end

"""
    substitute(f, op, identity)

Replace every generator `g` by `f(g)` and evaluate the sums and products,
using `identity` for the empty product. `f(g)` can be a matrix, a
bit-level operator, or anything with `*`, `+`, and scalar multiplication.
This is the generic route from the symbolic level to a representation.
"""
function substitute(f, op::Operator, identity)
    acc = zero(identity)
    for (fs, c) in op.terms
        acc += c * prod(f(g) for g in fs; init=identity)
    end
    return acc
end

"    prune(op; atol)\n\nDrop terms whose coefficient magnitude is at most `atol`."
function prune(op::Operator{L, S}; atol::Real=sqrt(eps(Float64))) where {L, S}
    return Operator{L, S}(filter(p -> abs(p.second) > atol, op.terms))
end

Base.real(a::Operator{L, S}) where {L, S} = Operator{L, real(S)}(Dict(fs => real(c) for (fs, c) in a.terms))
