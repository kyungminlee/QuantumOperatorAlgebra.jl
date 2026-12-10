export charge, charges, conserves, split_charge, fermion_parity

"""
    charge(q, factors)

Charge carried by a product of generators under the U(1) charge assignment
`q(species, label) -> number`: `+q` for a creation or S⁺ generator, `-q` for
an annihilation or S⁻ generator, zero for Sᶻ. A product with charge `Q`
maps the sector of total charge `N` to that of `N + Q`.

Examples: `(s, l) -> 1` is the particle number; `(s, l) -> l[2]` is twice Sᶻ
when the label is `(site, ±1)`; for a spin species `(s, l) -> 1` is total Sᶻ.
Majorana generators have no U(1) charge and throw; use
[`fermion_parity`](@ref).
"""
function charge(q, factors::AbstractVector{<:Generator})
    total = 0
    for g in factors
        k = g.kind
        if k == GAMMA
            throw(ArgumentError("the Majorana generator $g carries no U(1) charge; see fermion_parity"))
        elseif k == CREATION || k == RAISING
            total += q(g.species, g.label)
        elseif k == ANNIHILATION || k == LOWERING
            total -= q(g.species, g.label)
        end
    end
    return total
end

"    charges(q, op)\n\nSet of the charges of the terms of `op` as stored (no relation is applied\nfirst); see [`charge`](@ref)."
charges(q, op::Operator) = Set(charge(q, fs) for fs in keys(op.terms))

"""
    conserves(q, op)

Whether every term of `op` has zero charge under `q`, i.e. whether `op`
commutes with the total charge. The test is term by term on `op` as stored,
which is sufficient; an operator whose charged terms cancel only after
[`normal_order`](@ref) needs that call first.
"""
conserves(q, op::Operator) = all(iszero(charge(q, fs)) for fs in keys(op.terms))

"""
    split_charge(q, op)

Dictionary from charge to the part of `op` carrying it. The part with charge
`Q` maps the sector with total charge `N` into the sector `N + Q`, which is
what a sector-resolved matrix (see `sector_matrix`) needs.
"""
function split_charge(q, op::Operator{L, S}) where {L, S}
    parts = Dict{Any, Operator{L, S}}()
    for (fs, c) in op.terms
        part = get!(() -> Operator{L, S}(), parts, charge(q, fs))
        part.terms[fs] = c
    end
    return Dict(k => v for (k, v) in parts)
end

"""
    fermion_parity(op)

`1` if every term has an even number of fermionic (fermion or Majorana)
generators, `-1` if every term has an odd number, `nothing` if the terms
are mixed. The zero operator gives `1`. The terms are read as stored;
call [`normal_order`](@ref) first if terms may cancel.
"""
function fermion_parity(op::Operator)
    result = 0
    for fs in keys(op.terms)
        p = iseven(count(_isfermionic, fs)) ? 1 : -1
        result == 0 && (result = p)
        result == p || return nothing
    end
    return result == 0 ? 1 : result
end
