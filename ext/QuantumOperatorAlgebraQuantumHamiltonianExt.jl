module QuantumOperatorAlgebraQuantumHamiltonianExt

using QuantumOperatorAlgebra
using QuantumOperatorAlgebra: Generator, Species, Operator
using QuantumOperatorAlgebra: LOWERING, ZCOMPONENT, RAISING
using SparseArrays: sparse, SparseMatrixCSC
import QuantumHamiltonian as QH
using QuantumHamiltonian: HilbertSpace, AbstractHilbertSpace, AbstractHilbertSpaceRepresentation
using QuantumHamiltonian: AbstractOperator, PureOperator, SumOperator, NullOperator, pure_operator

const QOA = QuantumOperatorAlgebra

_default_site(::Species, label::Integer) = Int(label)
function _default_site(s::Species, label)
    throw(ArgumentError(
        "label $(repr(label)) of species $(s.name) is not an integer; " *
        "pass `site = (species, label) -> site_index`"
    ))
end

# State k (1-based) of a site with d states is the spin state m = S - (k - 1).
function _spin_generator(hs::HilbertSpace, g::Generator, i::Int, ::Type{T}) where {T}
    d = length(hs.sites[i].states)
    ts = g.species.twice_spin
    (ts == 0 || ts == d - 1) || throw(ArgumentError(
        "species $(g.species.name) has spin $(ts // 2) but site $i has $d states"
    ))
    d >= 2 || throw(ArgumentError("site $i has a single state and cannot hold a spin"))
    S = (d - 1) / 2
    if g.kind == RAISING
        return sum(pure_operator(hs, i, k, k + 1, T(sqrt(k * (d - k)))) for k in 1:(d-1))
    elseif g.kind == LOWERING
        return sum(pure_operator(hs, i, k + 1, k, T(sqrt(k * (d - k)))) for k in 1:(d-1))
    else
        return sum(pure_operator(hs, i, k, k, T(S - (k - 1))) for k in 1:d)
    end
end

function QOA.lower(
    op::Operator{L, S},
    hs::HilbertSpace;
    site=_default_site,
    eltype::Union{Nothing, Type}=nothing,
) where {L, S}
    T = if eltype !== nothing
        eltype
    elseif all(isreal, values(QOA.terms(op)))
        promote_type(real(S), Float64)
    else
        promote_type(S, ComplexF64)
    end
    nsites = length(hs.sites)
    slots = Dict{Tuple{Species, L}, Int}()
    owner = Dict{Int, Tuple{Species, L}}()
    for (factors, _) in QOA.terms(op), g in factors
        QOA.isspin(g.species) || throw(ArgumentError(
            "only spin generators can be lowered to a QuantumHamiltonian.HilbertSpace; got $g " *
            "(use a ParticleHilbertSpace of QuantumHamiltonianParticle for fermions and bosons)"
        ))
        m = (g.species, g.label)
        haskey(slots, m) && continue
        i = site(g.species, g.label)
        (i isa Integer && 1 <= i <= nsites) || throw(ArgumentError(
            "label $(repr(g.label)) maps to site $(repr(i)), outside 1:$nsites"
        ))
        prev = get!(owner, Int(i), m)
        prev == m || throw(ArgumentError(
            "modes $(prev[1].name)($(repr(prev[2]))) and $(m[1].name)($(repr(m[2]))) both map to site $i"
        ))
        slots[m] = Int(i)
    end
    out = SumOperator{T, UInt}(PureOperator{T, UInt}[])
    cache = Dict{Generator{L}, Any}()
    for (factors, c) in QOA.sortedterms(op)
        p = one(PureOperator{T, UInt}) * convert(T, c)
        for g in factors
            x = get!(() -> _spin_generator(hs, g, slots[(g.species, g.label)], T), cache, g)
            p = p * x
            p isa NullOperator && break
        end
        p isa NullOperator || (out = out + p)
    end
    return QH.simplify(out)
end

_space(hsr::AbstractHilbertSpaceRepresentation) = QH.basespace(hsr)

function QOA.sector_matrix(
    op::AbstractOperator,
    row::AbstractHilbertSpaceRepresentation,
    col::AbstractHilbertSpaceRepresentation;
    T::Type=ComplexF64,
)
    # ⟨ϕᵢ(row)| op |ϕⱼ(col)⟩ with every basis vector expanded in bit strings,
    # so symmetry-reduced representations (different irreps included) work
    m = QH.transition_matrix(row, col, op; tol=0)
    return convert(SparseMatrixCSC{T, Int}, m)
end

function QOA.sector_matrix(
    op::Operator,
    row::AbstractHilbertSpaceRepresentation,
    col::AbstractHilbertSpaceRepresentation;
    T::Type=ComplexF64,
    kwargs...,
)
    return QOA.sector_matrix(QOA.lower(op, _space(col); kwargs...), row, col; T=T)
end

function QOA.constrained_basis(
    hsr::AbstractHilbertSpaceRepresentation,
    constraints::Pair...;
    atol::Real=sqrt(eps(Float64)),
    kwargs...,
)
    basis = QH.get_basis_list(hsr)
    for (G, g) in constraints
        bitop = G isa Operator ? QOA.lower(G, _space(hsr); kwargs...) : G
        keep = similar(basis, 0)
        for b in basis
            d = zero(ComplexF64)
            for (brow, a) in QH.get_column_iterator(bitop, b)
                if brow == b
                    d += a
                elseif abs(a) > atol
                    throw(ArgumentError("constraint operator is not diagonal in the occupation basis"))
                end
            end
            abs(d - g) <= atol && push!(keep, b)
        end
        basis = keep
    end
    return sort!(basis)
end

function QOA.constrained_basis(hs::AbstractHilbertSpace, constraints::Pair...; kwargs...)
    return QOA.constrained_basis(QH.represent(hs), constraints...; kwargs...)
end

"""
    isequivalent(a, b, representation; atol=sqrt(eps), kwargs...)

Whether the symbolic operators `a` and `b` have the same matrix on the basis
of `representation` (components leaving the basis dropped): equality on a
subspace, e.g. the physical subspace of a parton construction, rather than
in the algebra. `kwargs` are passed to [`lower`](@ref).
"""
function QOA.isequivalent(
    a::Operator,
    b::Operator,
    hsr::AbstractHilbertSpaceRepresentation;
    atol::Real=sqrt(eps(Float64)),
    kwargs...,
)
    d = QOA.sector_matrix(a, hsr, hsr; kwargs...) - QOA.sector_matrix(b, hsr, hsr; kwargs...)
    return all(x -> abs(x) <= atol, d.nzval)
end

end # module
