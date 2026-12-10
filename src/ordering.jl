export normal_order, isnormalordered, isequivalent

# Canonical order of generators within a product:
#   0. creation operators, ascending in (species, label)
#   1. Majorana operators, ascending in (species, label)
#   2. spin operators, ascending in (species, label), and S⁻ Sᶻ S⁺ within a site
#   3. annihilation operators, descending in (species, label)
function _class(g::Generator)
    k = g.kind
    return k == CREATION ? 0 : k == GAMMA ? 1 : k == ANNIHILATION ? 3 : 2
end

function canonical_isless(a::Generator, b::Generator)
    (ca, cb) = (_class(a), _class(b))
    ca != cb && return ca < cb
    if a.species != b.species
        lt = isless(a.species, b.species)
        return ca == 3 ? !lt : lt
    elseif !isequal(a.label, b.label)
        lt = _label_isless(a, b)
        return ca == 3 ? !lt : lt
    else
        return a.kind < b.kind
    end
end

function _label_isless(a::Generator, b::Generator)
    try
        return isless(a.label, b.label)
    catch err
        err isa MethodError || rethrow()
        throw(ArgumentError(
            "labels $(repr(a.label)) and $(repr(b.label)) of species $(a.species.name) cannot be " *
            "compared with isless; ordering needs the labels of one species to be mutually " *
            "comparable (use map_labels to bring them to one shape)"
        ))
    end
end

_ishalf(g::Generator) = g.species.twice_spin == 1

# Whether the adjacent pair (a, b) can be rewritten.
function _reducible(a::Generator, b::Generator)
    a == b && _isfermionic(a) && return true
    isspin(a) && _ishalf(a) && samemode(a, b) && return true
    return canonical_isless(b, a)
end

"    isnormalordered(op)\n\nWhether every term of `op` is in canonical order."
function isnormalordered(op::Operator)
    for fs in keys(op.terms), i in 1:length(fs)-1
        _reducible(fs[i], fs[i+1]) && return false
    end
    return true
end

# Integer coefficients are carried as rationals while spin-1/2 relations are
# applied (see normal_order), so halving is always exact here.
_halve(c::T, what) where {T} = convert(T, c / 2)

# Rewrite the adjacent pair at position i of `fs` (which must be reducible),
# calling emit(factors, coefficient) for every resulting term.
function _rewrite(emit, fs::Vector{Generator{L}}, c, i::Int) where {L}
    (a, b) = (fs[i], fs[i+1])
    if a == b && _isfermionic(a)
        # c c = c† c† = 0;  γ γ = 1
        ismajorana(a) && emit(deleteat!(copy(fs), i:i+1), c)
        return
    end
    if isspin(a) && _ishalf(a) && samemode(a, b)
        (ka, kb) = (a.kind, b.kind)
        one_gen(g, x) = (r = deleteat!(copy(fs), i); r[i] = g; emit(r, x))
        scalar(x) = emit(deleteat!(copy(fs), i:i+1), x)
        z = Generator{L}(a.species, ZCOMPONENT, a.label)
        if ka == kb
            ka == ZCOMPONENT && scalar(_halve(_halve(c, "SᶻSᶻ = 1/4"), "SᶻSᶻ = 1/4"))
        elseif ka == LOWERING && kb == ZCOMPONENT      # S⁻Sᶻ = S⁻/2
            one_gen(a, _halve(c, "S⁻Sᶻ = S⁻/2"))
        elseif ka == ZCOMPONENT && kb == LOWERING      # SᶻS⁻ = -S⁻/2
            one_gen(b, -_halve(c, "SᶻS⁻ = -S⁻/2"))
        elseif ka == ZCOMPONENT && kb == RAISING       # SᶻS⁺ = S⁺/2
            one_gen(b, _halve(c, "SᶻS⁺ = S⁺/2"))
        elseif ka == RAISING && kb == ZCOMPONENT       # S⁺Sᶻ = -S⁺/2
            one_gen(a, -_halve(c, "S⁺Sᶻ = -S⁺/2"))
        elseif ka == LOWERING && kb == RAISING         # S⁻S⁺ = 1/2 - Sᶻ
            scalar(_halve(c, "S⁻S⁺ = 1/2 - Sᶻ"))
            one_gen(z, -c)
        else                                           # S⁺S⁻ = 1/2 + Sᶻ
            scalar(_halve(c, "S⁺S⁻ = 1/2 + Sᶻ"))
            one_gen(z, c)
        end
        return
    end
    swapped = copy(fs)
    (swapped[i], swapped[i+1]) = (b, a)
    if !samemode(a, b)
        emit(swapped, (_isfermionic(a) && _isfermionic(b)) ? -c : c)
    elseif isfermion(a)      # c c† = -c† c + 1
        emit(swapped, -c)
        emit(deleteat!(copy(fs), i:i+1), c)
    elseif isboson(a)        # b b† = b† b + 1
        emit(swapped, c)
        emit(deleteat!(copy(fs), i:i+1), c)
    else
        emit(swapped, c)
        rest = deleteat!(copy(fs), i)
        if a.kind == RAISING && b.kind == LOWERING      # S⁺S⁻ = S⁻S⁺ + 2Sᶻ
            rest[i] = Generator{L}(a.species, ZCOMPONENT, a.label)
            emit(rest, 2 * c)
        elseif a.kind == ZCOMPONENT                     # SᶻS⁻ = S⁻Sᶻ - S⁻
            rest[i] = b
            emit(rest, -c)
        else                                            # S⁺Sᶻ = SᶻS⁺ - S⁺
            rest[i] = a
            emit(rest, -c)
        end
    end
    return
end

function _first_reducible(fs::Vector)
    for j in 1:length(fs)-1
        _reducible(fs[j], fs[j+1]) && return j
    end
    return 0
end

# A boson or spin mode that occurs three or more times makes the plain
# depth-first rewrite revisit the same intermediate products exponentially
# often; such terms are processed with a worklist that merges like products.
function _has_repeated_mode(fs::Vector)
    n = length(fs)
    n < 3 && return false
    for i in 1:n-2
        a = fs[i]
        (isboson(a) || isspin(a)) || continue
        count = 1
        for j in i+1:n
            samemode(a, fs[j]) && (count += 1) >= 3 && return true
        end
    end
    return false
end

# Position of a term in the merging worklist: later rewrites of a product
# never increase (length, number of out-of-order pairs), so always taking a
# largest pending product lets equal products meet before either is expanded.
function _disorder(fs::Vector)
    n = 0
    for i in 1:length(fs)-1, j in i+1:length(fs)
        canonical_isless(fs[j], fs[i]) && (n += 1)
    end
    return n
end

function _order_merged!(out::Dict{K, T}, fs0::K, c0::T) where {K, T}
    levels = Dict{Tuple{Int, Int}, Dict{K, T}}()
    put(fs, c) = begin
        level = get!(() -> Dict{K, T}(), levels, (length(fs), _disorder(fs)))
        _add!(level, fs, c)
    end
    put(fs0, c0)
    while !isempty(levels)
        key = maximum(keys(levels))
        level = pop!(levels, key)
        for (fs, c) in level
            i = _first_reducible(fs)
            if i == 0
                _add!(out, fs, c)
            else
                _rewrite(put, fs, c, i)
            end
        end
    end
    return out
end

"""
    normal_order(op)

Bring every term to canonical order using the defining relations:

- fermions: `c c† = 1 - c† c` on one mode, anticommuting otherwise, `c² = 0`
- Majorana operators: `γ² = 1`, anticommuting with each other and with fermions
- bosons: `b b† = b† b + 1` on one mode, commuting otherwise
- spins: `[S⁺, S⁻] = 2Sᶻ`, `[Sᶻ, S±] = ±S±` on one site, commuting otherwise
- spins declared with `magnitude = 1//2`: additionally every product of two
  generators on one site is reduced (`(S⁺)² = 0`, `(Sᶻ)² = 1/4`, `S⁻S⁺ = 1/2 - Sᶻ`, ...);
  with integer coefficients the result must be integer, otherwise an `ArgumentError` asks
  for rational or floating-point coefficients
- different statistics commute (fermions and Majorana operators count as one)

The order is creation operators, Majorana operators, spin operators
(`S⁻ Sᶻ S⁺` per site), then annihilation operators. Two operators are equal
as elements of the algebra exactly when their normal-ordered forms are `==`.

Relations that hold only in a particular representation, such as
`(S⁺)^(2S+1) = 0` for an undeclared or larger magnitude, or a boson cutoff,
are not applied.

The labels of one species must be mutually comparable with `isless`.
"""
function normal_order(op::Operator{L, S}) where {L, S}
    T = promote_type(S, Int)
    if T <: Union{Integer, Complex{<:Integer}} && any(fs -> any(g -> isspin(g) && _ishalf(g), fs), keys(op.terms))
        # The spin-1/2 relations halve coefficients; individual terms may be
        # half-integer even when the sum is not (S⁻S⁺ + S⁺S⁻ = 1).
        R = T <: Integer ? Rational{T} : Complex{Rational{real(T)}}
        r = _normal_order(op, R)
        out = Dict{Vector{Generator{L}}, T}()
        for (fs, c) in r.terms
            (isinteger(real(c)) && isinteger(imag(c))) || throw(ArgumentError(
                "the spin-1/2 relations give the non-integer coefficient $c; use rational or " *
                "floating-point coefficients (for example multiply the operator by 1//1)"
            ))
            out[fs] = convert(T, c)
        end
        return Operator{L, T}(out)
    end
    return _normal_order(op, T)
end

function _normal_order(op::Operator{L}, ::Type{T}) where {L, T}
    K = Vector{Generator{L}}
    out = Dict{K, T}()
    stack = Tuple{K, T}[]
    push_stack(fs, c) = push!(stack, (fs, c))
    for (fs0, c0) in op.terms
        if _has_repeated_mode(fs0)
            _order_merged!(out, fs0, convert(T, c0))
            continue
        end
        push!(stack, (fs0, convert(T, c0)))
        while !isempty(stack)
            (fs, c) = pop!(stack)
            i = _first_reducible(fs)
            if i == 0
                _add!(out, fs, c)
            else
                _rewrite(push_stack, fs, c, i)
            end
        end
    end
    return Operator{L, T}(out)
end

_maxabs(op::Operator) = maximum(abs, values(op.terms); init=0.0)

"""
    isequivalent(a, b; atol=0, rtol=0)

Whether `a` and `b` are the same element of the algebra: their
normal-ordered forms agree. By default the comparison is exact. With a
tolerance, every coefficient of the normal-ordered difference must be at
most `max(atol, rtol * m)` in magnitude, where `m` is the largest
coefficient magnitude in the normal-ordered `a` and `b`. Either argument
can be a number.

`a ≈ b` is the same test with `rtol = sqrt(eps)`.
"""
function isequivalent(a::Operator, b::Operator; atol::Real=0, rtol::Real=0)
    (na, nb) = (normal_order(a), normal_order(b))
    d = na - nb
    (iszero(atol) && iszero(rtol)) && return iszero(d)
    tol = max(atol, rtol * max(_maxabs(na), _maxabs(nb)))
    return all(c -> abs(c) <= tol, values(d.terms))
end
isequivalent(a::Operator, x::Number; kwargs...) = isequivalent(a, _lift(a, x); kwargs...)
isequivalent(x::Number, a::Operator; kwargs...) = isequivalent(a, x; kwargs...)

function Base.isapprox(a::Operator, b::Operator; atol::Real=0, rtol::Real=sqrt(eps(Float64)))
    return isequivalent(a, b; atol=atol, rtol=rtol)
end
Base.isapprox(a::Operator, x::Number; kwargs...) = isapprox(a, _lift(a, x); kwargs...)
Base.isapprox(x::Number, a::Operator; kwargs...) = isapprox(a, x; kwargs...)

"""
    ishermitian(op; atol=0, rtol=0)

Whether `op` equals its adjoint as an element of the algebra
(see [`isequivalent`](@ref) for the tolerances).
"""
LinearAlgebra.ishermitian(a::Operator; kwargs...) = isequivalent(a, a'; kwargs...)
