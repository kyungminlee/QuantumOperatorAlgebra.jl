export sitesplit

"""
    sitesplit(op, layout)

Decompose every term of `op` into per-site factors, the input an MPO
builder needs. `layout(species, label) -> site::Int` places every mode.

Returns a vector, in [`sortedterms`](@ref) order, of named tuples
`(coefficient, factors)` where `factors` is a vector of
`site => generators` with sites ascending and, within a site, the
generators in the order written. Generators are moved by a stable sort on
the site, and the sign from exchanging fermionic generators of different
sites is folded into the coefficient. No relation is applied within a site
and no Jordan-Wigner string is inserted: an odd number of fermionic
generators on a site still needs its string to the left (or right) in the
matrix-product form.

The terms are taken as stored; call [`normal_order`](@ref) first to merge
equal products.
"""
function sitesplit(op::Operator{L, S}, layout) where {L, S}
    T = promote_type(S, Int)
    Item = @NamedTuple{coefficient::T, factors::Vector{Pair{Int, Vector{Generator{L}}}}}
    out = Item[]
    for (fs, c) in sortedterms(op)
        sites = Int[layout(g.species, g.label) for g in fs]
        sign = 1
        for b in eachindex(fs), a in 1:(b - 1)
            if sites[a] > sites[b] && _isfermionic(fs[a]) && _isfermionic(fs[b])
                sign = -sign
            end
        end
        factors = Pair{Int, Vector{Generator{L}}}[]
        for k in sortperm(sites; alg=MergeSort)
            if isempty(factors) || factors[end].first != sites[k]
                push!(factors, sites[k] => Generator{L}[])
            end
            push!(factors[end].second, fs[k])
        end
        push!(out, (coefficient=convert(T, sign * c), factors=factors))
    end
    return out
end
