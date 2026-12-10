export normal_order, isnormalordered, isequivalent

# Canonical order of generators within a product:
#   1. creation operators, ascending in (species, label)
#   2. spin operators, ascending in (species, label), and S⁻ Sᶻ S⁺ within a site
#   3. annihilation operators, descending in (species, label)
# With this choice the adjoint of a canonical product is canonical up to
# reordering of commuting spin sites.
_class(g::Generator) = g.kind == CREATION ? 0 : g.kind == ANNIHILATION ? 2 : 1

function canonical_isless(a::Generator, b::Generator)
    (ca, cb) = (_class(a), _class(b))
    ca != cb && return ca < cb
    if a.species != b.species
        lt = isless(a.species, b.species)
        return ca == 2 ? !lt : lt
    elseif !isequal(a.label, b.label)
        lt = isless(a.label, b.label)
        return ca == 2 ? !lt : lt
    else
        return a.kind < b.kind
    end
end

"    isnormalordered(op)\n\nWhether every term of `op` is in canonical order."
function isnormalordered(op::Operator)
    for fs in keys(op.terms), i in 1:length(fs)-1
        (a, b) = (fs[i], fs[i+1])
        (canonical_isless(b, a) || (a == b && isfermion(a))) && return false
    end
    return true
end

"""
    normal_order(op)

Bring every term to canonical order using the defining relations:

- fermions: `c c† = 1 - c† c` on one mode, anticommuting otherwise, `c² = 0`
- bosons: `b b† = b† b + 1` on one mode, commuting otherwise
- spins: `[S⁺, S⁻] = 2Sᶻ`, `[Sᶻ, S±] = ±S±` on one site, commuting otherwise
- different statistics commute

The order is creation operators, then spin operators (`S⁻ Sᶻ S⁺` per site),
then annihilation operators. Two operators are equal as elements of the
algebra exactly when their normal-ordered forms are `==`.

Relations that hold only in a particular representation, such as
`(S⁺)^(2S+1) = 0` or a boson cutoff, are not applied.
"""
function normal_order(op::Operator{L, S}) where {L, S}
    T = promote_type(S, Int)
    K = Vector{Generator{L}}
    out = Dict{K, T}()
    stack = Tuple{K, T}[(fs, convert(T, c)) for (fs, c) in op.terms]
    while !isempty(stack)
        (fs, c) = pop!(stack)
        i = 0
        vanish = false
        for j in 1:length(fs)-1
            (a, b) = (fs[j], fs[j+1])
            if a == b && isfermion(a)
                vanish = true
                break
            elseif canonical_isless(b, a)
                i = j
                break
            end
        end
        vanish && continue
        if i == 0
            _add!(out, fs, c)
            continue
        end
        (a, b) = (fs[i], fs[i+1])
        swapped = copy(fs)
        (swapped[i], swapped[i+1]) = (b, a)
        if !samemode(a, b)
            push!(stack, (swapped, (isfermion(a) && isfermion(b)) ? -c : c))
        elseif isfermion(a)      # c c† = -c† c + 1
            push!(stack, (swapped, -c))
            push!(stack, (deleteat!(copy(fs), i:i+1), c))
        elseif isboson(a)        # b b† = b† b + 1
            push!(stack, (swapped, c))
            push!(stack, (deleteat!(copy(fs), i:i+1), c))
        else
            push!(stack, (swapped, c))
            rest = deleteat!(copy(fs), i)
            if a.kind == RAISING && b.kind == LOWERING      # S⁺S⁻ = S⁻S⁺ + 2Sᶻ
                rest[i] = Generator{L}(a.species, ZCOMPONENT, a.label)
                push!(stack, (rest, 2 * c))
            elseif a.kind == ZCOMPONENT                     # SᶻS⁻ = S⁻Sᶻ - S⁻
                rest[i] = b
                push!(stack, (rest, -c))
            else                                            # S⁺Sᶻ = SᶻS⁺ - S⁺
                rest[i] = a
                push!(stack, (rest, -c))
            end
        end
    end
    return Operator{L, T}(out)
end

"    isequivalent(a, b)\n\nWhether `a` and `b` are the same element of the algebra."
isequivalent(a::Operator, b::Operator) = iszero(normal_order(a - b))

LinearAlgebra.ishermitian(a::Operator) = isequivalent(a, a')
