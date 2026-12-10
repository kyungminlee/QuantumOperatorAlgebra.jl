using Test
using LinearAlgebra
using SparseArrays
using Random
using QuantumOperatorAlgebra
const QOA = QuantumOperatorAlgebra

@testset "QuantumOperatorAlgebra" begin

@testset "construction" begin
    c = fermion(:c); b = boson(:b); S = spin(:S)
    @test isfermion(c) && isboson(b) && isspin(S)
    @test c(1) == annihilation(c, 1)
    @test c(1)' == creation(c, 1)
    @test occupation(c, 1) == c(1)' * c(1)
    @test S(1, :+)' == S(1, :-)
    @test S(1, :z)' == S(1, :z)
    @test_throws ArgumentError S(1)
    @test_throws ArgumentError S(1, :w)
    @test_throws ArgumentError Generator(c, QOA.RAISING, 1)
    @test_throws ArgumentError Generator(S, QOA.CREATION, 1)
    @test iszero(c(1) - c(1))
    @test degree(c(1)' * c(2) + 3) == 2
    @test one(c(1)) * c(1) == c(1)
    @test (c(1) + I) - 1 == c(1)
    @test (2 * c(1)) / 2 == c(1)
    @test (c(1)' * c(2))' == c(2)' * c(1)
    @test c(1)^2 == c(1) * c(1)
    @test labels(c(1)' * b(2)) == Set([(c, 1), (b, 2)])
    @test sprint(show, c(1)' * c(2)) == "c†(1) c(2)"
    @test sprint(show, zero(c(1))) == "0"
end

@testset "fermion" begin
    c = fermion(:c); d = fermion(:d)
    for i in 1:3, j in 1:3
        @test normal_order(anticommutator(c(i), c(j)')) == (i == j ? one(c(1)) : zero(c(1)))
        @test iszero(normal_order(anticommutator(c(i), c(j))))
        @test iszero(normal_order(anticommutator(c(i), d(j)')))
    end
    @test iszero(normal_order(c(1) * c(1)))
    @test iszero(normal_order(c(1)' * c(2)' * c(1)'))
    n = occupation(c, 1)
    @test isequivalent(n * n, n)
    @test isequivalent(commutator(n, c(1)'), c(1)')
    # labels can be anything ordered
    cu = c((1, :up)); cd = c((1, :dn))
    @test isequivalent(cu * cd, -cd * cu)
    h = c([0, 0])' * c([1, 0])
    @test ishermitian(h + h')
    @test !ishermitian(h)
end

@testset "boson" begin
    b = boson(:b); c = fermion(:c)
    for i in 1:2, j in 1:2
        @test normal_order(commutator(b(i), b(j)')) == (i == j ? one(b(1)) : zero(b(1)))
        @test iszero(normal_order(commutator(b(i), b(j))))
        @test iszero(normal_order(commutator(b(i), c(j)')))
    end
    n = occupation(b, 1)
    @test isequivalent(commutator(n, b(1)'), b(1)')
    @test isequivalent(b(1)^2 * (b(1)')^2, (b(1)')^2 * b(1)^2 + 4n + 2)
end

@testset "spin" begin
    S = spin(:S)
    (x, y, z) = (S(1, :x), S(1, :y), S(1, :z))
    @test isequivalent(commutator(x, y), im * z)
    @test isequivalent(commutator(y, z), im * x)
    @test isequivalent(commutator(z, x), im * y)
    @test iszero(normal_order(commutator(x, S(2, :y))))
    S2 = x^2 + y^2 + z^2
    for o in (x, y, z)
        @test iszero(normal_order(commutator(S2, o)))
    end
    heis = sum(S(1, a) * S(2, a) for a in (:x, :y, :z))
    @test ishermitian(heis)
    @test isequivalent(heis, S(1, :z) * S(2, :z) + (S(1, :+) * S(2, :-) + S(1, :-) * S(2, :+)) / 2)
    tot = [S(1, a) + S(2, a) for a in (:x, :y, :z)]
    for t in tot
        @test iszero(normal_order(commutator(heis, t)))
    end
end

@testset "normal order" begin
    c = fermion(:c); b = boson(:b); S = spin(:S)
    op = c(2) * S(1, :+) * b(1) * c(1)' * S(1, :-) * b(1)' * c(2)'
    no = normal_order(op)
    @test isnormalordered(no)
    @test !isnormalordered(op)
    @test normal_order(no) == no
    @test normal_order(normal_order(op)') == normal_order(op')
    @test map_labels((s, l) -> l + 1, c(1)' * c(2)) == c(2)' * c(3)
    @test map_labels((s, l) -> 1, c(1)' * c(2) - c(2)' * c(1)) |> iszero
    @test prune(1e-12 * c(1) + c(2)) == 1.0 * c(2)
    @test isapprox(1.0 * c(1), (1.0 + 1e-12) * c(1))
end

# Explicit matrices: fermion modes first (Jordan-Wigner), then bosons with a
# cutoff, then spins of magnitude Sval.
function matrix_model(fermions, bosons, spins, cutoff, Sval)
    dims = vcat(fill(2, length(fermions)), fill(cutoff + 1, length(bosons)), fill(Int(2Sval + 1), length(spins)))
    embed(m, pos, filler=d -> sparse(1.0I, d, d)) =
        reduce(kron, [k == pos ? m : (k < pos ? filler(dims[k]) : sparse(1.0I, dims[k], dims[k])) for k in eachindex(dims)])
    a = sparse([0.0 1.0; 0.0 0.0])
    zf = sparse([1.0 0.0; 0.0 -1.0])
    bm = spdiagm(1 => sqrt.(1:cutoff))
    ms = Sval:-1:-Sval
    sz = spdiagm(0 => collect(float.(ms)))
    sp = spdiagm(1 => [sqrt(Sval * (Sval + 1) - m * (m + 1)) for m in ms[2:end]])
    table = Dict{Any, Any}()
    for (k, key) in enumerate(fermions)
        table[key] = embed(a, k, d -> zf)
    end
    for (k, key) in enumerate(bosons)
        table[key] = embed(bm, length(fermions) + k)
    end
    for (k, key) in enumerate(spins)
        pos = length(fermions) + length(bosons) + k
        table[(key, :z)] = embed(sz, pos)
        table[(key, :+)] = embed(sp, pos)
    end
    function f(g)
        key = (g.species, g.label)
        g.kind == QOA.ANNIHILATION && return table[key]
        g.kind == QOA.CREATION && return sparse(table[key]')
        g.kind == QOA.ZCOMPONENT && return table[(key, :z)]
        g.kind == QOA.RAISING && return table[(key, :+)]
        return sparse(table[(key, :+)]')
    end
    nb = [diag(table[key]' * table[key]) for key in bosons]
    return (f, sparse(1.0I, prod(dims), prod(dims)), nb)
end

@testset "matrix check" begin
    c = fermion(:c); d = fermion(:d); b = boson(:b); S = spin(:S)
    fermions = [(c, 1), (c, 2), (d, 1)]
    bosons = [(b, 1), (b, 2)]
    spins = [(S, 1), (S, 2)]
    atoms = vcat(
        [s(l) for (s, l) in vcat(fermions, bosons)],
        [s(l)' for (s, l) in vcat(fermions, bosons)],
        [s(l, a) for (s, l) in spins for a in (:+, :-, :z)],
    )
    cutoff = 6
    maxlen = 5
    rng = MersenneTwister(1)
    for Sval in (1//2, 1)
        (f, id, nb) = matrix_model(fermions, bosons, spins, cutoff, Sval)
        # the boson algebra is exact only away from the cutoff
        cols = findall(i -> all(n[i] <= cutoff - maxlen + 0.5 for n in nb), 1:size(id, 1))
        for _ in 1:60
            op = sum(rand(rng, -3:3) * prod(rand(rng, atoms) for _ in 1:rand(rng, 1:maxlen)) for _ in 1:3)
            no = normal_order(op)
            @test isnormalordered(no)
            m1 = substitute(f, op, id)
            m2 = substitute(f, no, id)
            @test norm(m1[:, cols] - m2[:, cols]) < 1e-9
        end
    end
end

end

include("test_extras.jl")

if Base.find_package("QuantumHamiltonianParticle") !== nothing
    include("test_particle_lowering.jl")
    include("test_sectors.jl")
end

if Base.find_package("HartreeFockBogoliubov") !== nothing
    include("test_hfb_conversion.jl")
end
