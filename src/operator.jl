export Operator
export creation, annihilation, occupation, spinop
export terms, sortedterms, labels, degree
export map_labels, substitute, prune
export commutator, anticommutator, nested_commutator
export add!, coefficient, constant, map_coefficients, split_degree
export hermitian_part, antihermitian_part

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
_key(::Type{L}, fs::Vector{Generator{L}}) where {L} = fs
_key(::Type{L}, fs) where {L} = convert(Vector{Generator{L}}, fs)

# A fresh term dictionary of the requested type. Keys are shared with `op`
# when the label type agrees; key vectors are never mutated by this package.
_fresh(::Type{Operator{L, S}}, op::Operator{L, S}) where {L, S} = copy(op.terms)
function _fresh(::Type{Operator{L, S}}, op::Operator) where {L, S}
    out = Dict{Vector{Generator{L}}, S}()
    sizehint!(out, length(op.terms))
    for (fs, c) in op.terms
        out[_key(L, fs)] = convert(S, c)
    end
    return out
end
Operator{L, S}(op::Operator) where {L, S} = Operator{L, S}(_fresh(Operator{L, S}, op))

"""
    Operator{L, S}(pairs)
    Operator(pairs::AbstractVector{<:Pair})

Build an operator from an iterable of `factors => coefficient`, where
`factors` is a vector of [`Generator`](@ref)s (empty for the identity).
Repeated products are summed. This is linear in the number of terms, unlike
accumulating with `+`.
"""
function Operator{L, S}(pairs) where {L, S}
    out = Dict{Vector{Generator{L}}, S}()
    for (fs, c) in pairs
        _add!(out, convert(Vector{Generator{L}}, collect(fs)), c)
    end
    return Operator{L, S}(out)
end
function Operator(pairs::AbstractVector{<:Pair})
    isempty(pairs) && throw(ArgumentError("cannot infer the type of an empty operator; use Operator{L, S}(pairs)"))
    L = mapreduce(p -> mapreduce(g -> typeof(g.label), typejoin, p.first; init=Union{}), typejoin, pairs)
    L === Union{} && throw(ArgumentError("cannot infer the label type; use Operator{L, S}(pairs)"))
    S = mapreduce(p -> typeof(p.second), promote_type, pairs)
    return Operator{L, S}(pairs)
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
    ismajorana(s) && return Operator(Generator(s, GAMMA, label))
    return annihilation(s, label)
end
(s::Species)(label, component::Symbol) = spinop(s, label, component)

# --- queries ---

"""
    TermsView

Read-only dictionary view of the terms of an [`Operator`](@ref), returned by
[`terms`](@ref).
"""
struct TermsView{L, S} <: AbstractDict{Vector{Generator{L}}, S}
    terms::Dict{Vector{Generator{L}}, S}
end
Base.length(v::TermsView) = length(v.terms)
Base.iterate(v::TermsView, state...) = iterate(v.terms, state...)
Base.haskey(v::TermsView, key) = haskey(v.terms, key)
Base.get(v::TermsView, key, default) = get(v.terms, key, default)
Base.getindex(v::TermsView, key) = v.terms[key]
Base.keys(v::TermsView) = keys(v.terms)
Base.values(v::TermsView) = values(v.terms)

"""
    terms(op)

Read-only dictionary of `factors => coefficient`, in no particular order;
see [`sortedterms`](@ref) for a reproducible order. `factors` is the vector
of generators of one product, in the order written (empty for the identity).
The key vectors are shared with `op` and must not be mutated.
"""
terms(op::Operator) = TermsView(op.terms)

_termkey(fs) = (length(fs), [(g.species, g.label, Int(g.kind)) for g in fs])

"""
    sortedterms(op)

Vector of `factors => coefficient` pairs in a deterministic order: by number
of generators, then generator by generator on `(species, label, kind)`.
When the labels cannot be compared with `isless`, their printed form is used
instead. Printing and the lowerings iterate in this order.
"""
function sortedterms(op::Operator)
    out = collect(op.terms)
    try
        sort!(out; by=p -> _termkey(p.first))
    catch err
        err isa MethodError || rethrow()
        sort!(out; by=p -> (length(p.first), [repr(g) for g in p.first]))
    end
    return out
end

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
Base.isequal(a::Operator, b::Operator) = isequal(a.terms, b.terms)
function Base.:(==)(a::Operator, x::Number)
    iszero(x) && return iszero(a)
    return length(a) == 1 && constant(a) == x
end
Base.:(==)(x::Number, a::Operator) = a == x
Base.hash(op::Operator, h::UInt) = hash(op.terms, hash(:Operator, h))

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
    out = _fresh(T, a)
    L = _labeltype(T)
    for (fs, c) in b.terms
        _add!(out, _key(L, fs), sign * c)
    end
    return T(out)
end
_labeltype(::Type{Operator{L, S}}) where {L, S} = L

"""
    add!(acc, x, coeff=1)

Add `coeff * x` to the operator `acc` in place and return `acc`. `x` is an
operator, a generator, or a number; its labels and coefficients must be
convertible to those of `acc`. Use this (or the bulk constructor
`Operator{L, S}(pairs)`) to accumulate many terms: `acc += term` copies `acc`
every time.
"""
function add!(acc::Operator{L, S}, x::Operator, coeff::Number=1) where {L, S}
    x === acc && (x = copy(x))
    for (fs, c) in x.terms
        _add!(acc.terms, _key(L, fs), c * coeff)
    end
    return acc
end
function add!(acc::Operator{L, S}, x::Number, coeff::Number=1) where {L, S}
    _add!(acc.terms, Generator{L}[], x * coeff)
    return acc
end
function add!(acc::Operator{L, S}, g::Generator, coeff::Number=1) where {L, S}
    _add!(acc.terms, Generator{L}[g], coeff)
    return acc
end

function Base.sum(ops::AbstractArray{<:Operator})
    if isempty(ops)
        T = eltype(ops)
        isconcretetype(T) || throw(ArgumentError("cannot sum an empty collection of operators of unknown type"))
        return zero(T)
    end
    T = mapreduce(typeof, _join, ops)
    acc = zero(T)
    for op in ops
        add!(acc, op)
    end
    return acc
end

Base.:+(a::Operator) = a
Base.:-(a::Operator{L, S}) where {L, S} = Operator{L, S}(Dict{Vector{Generator{L}}, S}(fs => -c for (fs, c) in a.terms))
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
    L = _labeltype(T)
    out = _fresh(T, zero(T))
    sizehint!(out, length(a.terms) * length(b.terms))
    for (fa, ca) in a.terms, (fb, cb) in b.terms
        fs = Vector{Generator{L}}(undef, length(fa) + length(fb))
        copyto!(fs, 1, fa, 1, length(fa))
        copyto!(fs, length(fa) + 1, fb, 1, length(fb))
        _add!(out, fs, ca * cb)
    end
    return T(out)
end
Base.:*(a::Operator, x::UniformScaling) = a * x.λ
Base.:*(x::UniformScaling, a::Operator) = x.λ * a
Base.broadcastable(a::Operator) = Ref(a)

Base.:^(a::Operator, n::Integer) = Base.power_by_squaring(a, n)

function Base.adjoint(a::Operator{L, S}) where {L, S}
    out = empty(a.terms)
    for (fs, c) in a.terms
        _add!(out, Generator{L}[adjoint(g) for g in Iterators.reverse(fs)], conj(c))
    end
    return Operator{L, S}(out)
end

Base.conj(a::Operator{L, S}) where {L, S} = Operator{L, S}(Dict{Vector{Generator{L}}, S}(fs => conj(c) for (fs, c) in a.terms))

"    commutator(a, b) = a*b - b*a"
commutator(a::Operator, b::Operator) = a * b - b * a
"    anticommutator(a, b) = a*b + b*a"
anticommutator(a::Operator, b::Operator) = a * b + b * a
commutator(a::Operator{L, S}, x::Number) where {L, S} = Operator{L, promote_type(S, typeof(x))}()
commutator(x::Number, a::Operator) = commutator(a, x)
anticommutator(a::Operator, x::Number) = 2 * (a * x)
anticommutator(x::Number, a::Operator) = 2 * (x * a)

"""
    nested_commutator(a, b, n)

`[a, [a, ... [a, b]]]` with `n` commutators (`b` itself for `n = 0`), the
building block of a Baker-Campbell-Hausdorff or Schrieffer-Wolff expansion.
Pass `order=true` to normal-order after every step, which keeps the number
of terms down.
"""
function nested_commutator(a::Operator, b::Operator, n::Integer; order::Bool=false)
    n >= 0 || throw(ArgumentError("n must be nonnegative"))
    out = b
    for _ in 1:n
        out = commutator(a, out)
        order && (out = normal_order(out))
    end
    return out
end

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
    substitute(f, op)

Operator-valued substitution: every generator `g` is replaced by the
operator (or number) `f(g)`. This is how a parton decomposition, a
Bogoliubov rotation, or any other change of variables is written.
"""
function substitute(f, op::Operator)
    acc = nothing
    for (fs, c) in op.terms
        val = isempty(fs) ? c : c * prod(f(g) for g in fs)
        acc = acc === nothing ? val : acc + val
    end
    acc === nothing && return op
    return acc isa Number ? _lift(op, acc) : acc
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

"""
    real(op), imag(op), conj(op)

Act on the coefficients only; the generators are left alone. `real(op)` is
therefore not the Hermitian part of `op`: see [`hermitian_part`](@ref).
"""
function Base.real(a::Operator{L, S}) where {L, S}
    T = S <: Complex ? real(S) : S
    return Operator{L, T}(Dict{Vector{Generator{L}}, T}(fs => real(c) for (fs, c) in a.terms))
end
function Base.imag(a::Operator{L, S}) where {L, S}
    T = S <: Complex ? real(S) : S
    return Operator{L, T}(Dict{Vector{Generator{L}}, T}(fs => imag(c) for (fs, c) in a.terms))
end
Base.isreal(a::Operator) = all(isreal, values(a.terms))

"    hermitian_part(op) = (op + op') / 2"
hermitian_part(a::Operator) = _half(a + a')
"    antihermitian_part(op) = (op - op') / 2"
antihermitian_part(a::Operator) = _half(a - a')
_half(a::Operator{L, S}) where {L, S} = S <: Union{Integer, Complex{<:Integer}} ? a // 2 : a / 2

"""
    coefficient(op, factors)
    coefficient(op, monomial)

Coefficient of the product `factors` (a vector of generators, or an
operator with exactly one term of coefficient one) in `op` as stored; zero
if absent. No reordering is done: normal-order `op` first if needed.
"""
function coefficient(op::Operator{L, S}, factors::AbstractVector{<:Generator}) where {L, S}
    return get(op.terms, _key(L, factors), zero(S))
end
function coefficient(op::Operator, monomial::Operator)
    if length(monomial) != 1 || !isone(first(values(monomial.terms)))
        throw(ArgumentError("the second argument must be a single product with coefficient one"))
    end
    return coefficient(op, first(keys(monomial.terms)))
end
coefficient(op::Operator, g::Generator) = coefficient(op, [g])

"    constant(op)\n\nCoefficient of the identity in `op` as stored."
constant(op::Operator{L, S}) where {L, S} = get(op.terms, Generator{L}[], zero(S))

"""
    filter(f, op)

Keep the terms for which `f(factors, coefficient)` is true.
"""
function Base.filter(f, op::Operator{L, S}) where {L, S}
    return Operator{L, S}(filter(p -> f(p.first, p.second), op.terms))
end

"    map_coefficients(f, op)\n\nApply `f` to every coefficient."
function map_coefficients(f, op::Operator{L, S}) where {L, S}
    T = isempty(op.terms) ? S : mapreduce(c -> typeof(f(c)), promote_type, values(op.terms))
    return Operator{L, T}(Dict{Vector{Generator{L}}, T}(fs => f(c) for (fs, c) in op.terms))
end

"    split_degree(op)\n\nDictionary from the number of generators to the part of `op` with that many."
function split_degree(op::Operator{L, S}) where {L, S}
    out = Dict{Int, Operator{L, S}}()
    for (fs, c) in op.terms
        part = get!(() -> Operator{L, S}(), out, length(fs))
        part.terms[fs] = c
    end
    return out
end
