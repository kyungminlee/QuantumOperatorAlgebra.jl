export GaussianState, vacuum, expectation, vacuum_expectation, meanfield

"""
    GaussianState(pair)
    GaussianState(; rho, kappa)

A state fixed by its two-point functions, in which every expectation value
follows from Wick's theorem (no condensate: one-point functions vanish).

`pair(g1, g2)` returns `⟨g1 g2⟩` for two [`Generator`](@ref)s. The keyword
form builds it from `rho(a, b) = ⟨a† b⟩` and `kappa(a, b) = ⟨a b⟩`, where
`a` and `b` are modes `(species, label)`; both default to zero, which is
the vacuum. The remaining contractions follow from the (anti)commutation
relations: `⟨a b†⟩ = δ ∓ rho(b, a)` and `⟨a† b†⟩ = conj(kappa(b, a))`.
Contractions between a fermion and a boson are zero. Majorana generators
need the `pair` form.

`rho(a, b) = ⟨a† b⟩` is the transpose of the density matrix
`ρ_ij = ⟨c_j† c_i⟩` of Ring and Schuck. A user-supplied `pair` must be
consistent with the (anti)commutators, `⟨g1 g2⟩ ± ⟨g2 g1⟩ = {g1, g2}` or
`[g1, g2]`; this is not checked, and an inconsistent `pair` makes the
result depend on how the operator is written.
"""
struct GaussianState{F}
    pair::F
end

_zero_two_point(a, b) = 0

function GaussianState(; rho=_zero_two_point, kappa=_zero_two_point)
    function pair(g1::Generator, g2::Generator)
        (ismajorana(g1) || ismajorana(g2)) && throw(ArgumentError(
            "a Majorana contraction needs GaussianState(pair) with pair(g1, g2) = ⟨g1 g2⟩"))
        g1.species.statistics == g2.species.statistics || return 0
        m1 = (g1.species, g1.label)
        m2 = (g2.species, g2.label)
        if g1.kind == CREATION
            return g2.kind == ANNIHILATION ? rho(m1, m2) : conj(kappa(m2, m1))
        elseif g2.kind == ANNIHILATION
            return kappa(m1, m2)
        else
            delta = samemode(g1, g2) ? 1 : 0
            return isfermion(g1) ? delta - rho(m2, m1) : delta + rho(m2, m1)
        end
    end
    return GaussianState(pair)
end

"    vacuum()\n\nThe state annihilated by every annihilation operator."
vacuum() = GaussianState()

function _check_wick(fs)
    for g in fs
        isspin(g) && throw(ArgumentError("Wick's theorem does not apply to the spin generator $g"))
    end
end

function _contraction(state::GaussianState, g1::Generator, g2::Generator)
    _isfermionic(g1) == _isfermionic(g2) || return 0
    return state.pair(g1, g2)
end

function _wick(fs::AbstractVector{<:Generator}, state::GaussianState)
    n = length(fs)
    n == 0 && return 1
    isodd(n) && return 0
    n == 2 && return _contraction(state, fs[1], fs[2])
    g1 = fs[1]
    acc = 0
    sign = 1
    for j in 2:n
        x = _contraction(state, g1, fs[j])
        if !iszero(x)
            rest = [fs[k] for k in 2:n if k != j]
            acc += (_isfermionic(g1) ? sign : 1) * x * _wick(rest, state)
        end
        _isfermionic(fs[j]) && (sign = -sign)
    end
    return acc
end

"""
    expectation(op, state::GaussianState)

Expectation value of `op` by Wick's theorem, with fermion signs. The
operator is used as written; no normal ordering is needed. Spin generators
throw.
"""
function expectation(op::Operator, state::GaussianState)
    acc = 0
    for (fs, c) in op.terms
        _check_wick(fs)
        acc += c * _wick(fs, state)
    end
    return acc
end

"    vacuum_expectation(op) = expectation(op, vacuum())"
vacuum_expectation(op::Operator) = expectation(op, vacuum())

"""
    meanfield(op, state::GaussianState)

Mean-field (Hartree-Fock-Bogoliubov) decoupling of `op` about `state`. A
product of `2p ≥ 4` generators becomes

    Σ_{i<j} ± ⟨product without gᵢ gⱼ⟩ gᵢ gⱼ - (p - 1) ⟨product⟩

so every channel (direct, exchange, pairing) is kept, and the result has
the same expectation value in `state` as `op`. Terms with at most two
generators are kept as they are. Products of an odd number (three or more)
of generators, and spin generators in a product that would be decoupled,
throw.
"""
function meanfield(op::Operator{L, S}, state::GaussianState) where {L, S}
    out = Pair{Vector{Generator{L}}, Number}[]
    for (fs, c) in op.terms
        n = length(fs)
        if n <= 2
            push!(out, fs => c)
            continue
        end
        isodd(n) && throw(ArgumentError("cannot decouple a product of $n generators"))
        _check_wick(fs)
        total = 0
        nf_i = 0      # fermionic generators before i
        for i in 1:n
            fi = _isfermionic(fs[i])
            nf_j = nf_i   # fermionic generators before j, not counting i
            for j in (i + 1):n
                fj = _isfermionic(fs[j])
                sign = (fi && isodd(nf_i) ? -1 : 1) * (fj && isodd(nf_j) ? -1 : 1)
                rest = [fs[k] for k in 1:n if k != i && k != j]
                w = _wick(rest, state)
                if !iszero(w)
                    push!(out, [fs[i], fs[j]] => c * sign * w)
                    total += sign * w * _contraction(state, fs[i], fs[j])
                end
                fj && (nf_j += 1)
            end
            fi && (nf_i += 1)
        end
        # each complete pairing was counted p times
        p = n ÷ 2
        full = total isa Integer ? total ÷ p : total / p
        iszero(full) || push!(out, Generator{L}[] => -(p - 1) * c * full)
    end
    T = mapreduce(x -> typeof(x.second), promote_type, out; init=S)
    return Operator{L, T}(out)
end
