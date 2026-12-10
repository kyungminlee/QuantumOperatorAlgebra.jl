using QuantumHamiltonian: represent, dimension
import QuantumHamiltonianParticle as QHP

@testset "lower to ParticleHilbertSpace" begin
    up, dn, b, S = fermion(:up), fermion(:dn), boson(:b), spin(:S)

    @testset "mixed species" begin
        ps = QHP.ParticleSector(QHP.Fermion(:up), QHP.Fermion(:dn), QHP.Boson(:b, 2), QHP.Spin(:S, 2))
        site = QHP.ParticleSite([
            QHP.ParticleState(ps, "$u$d$n$s", [u, d, n, s])
            for u in 0:1 for d in 0:1 for n in 0:2 for s in 0:2
        ])
        hs = QHP.ParticleHilbertSpace([site, site])
        hsr = represent(hs)
        D = dimension(hsr)
        mat(op) = Matrix(represent(hsr, lower(op, hs)))

        @test mat(one(up(1))) == I(D)
        @test iszero(mat(anticommutator(up(1), dn(2)')))
        @test iszero(mat(anticommutator(up(2), dn(1))))
        @test iszero(mat(anticommutator(up(1), up(2)')))
        @test mat(anticommutator(dn(2), dn(2)')) == I(D)
        @test iszero(mat(commutator(up(1), S(1, :z))))
        @test iszero(mat(commutator(dn(2)' * dn(1), b(1))))
        @test mat(up(1)')' == mat(up(1))

        # spin 1
        @test mat(sum(S(1, a)^2 for a in (:x, :y, :z))) ≈ 2 * I(D)
        @test mat(commutator(S(2, :+), S(2, :-))) ≈ mat(2 * S(2, :z))

        # boson cut off at 2: [b, b†] = 1 below the cutoff, -2 at it
        d = diag(mat(commutator(b(1), b(1)')))
        @test sort(unique(round.(Int, d))) == [-2, 1]
        @test sort(unique(round.(Int, diag(mat(b(2)' * b(2)))))) == [0, 1, 2]

        # normal ordering is an identity of the matrices (no bosons: cutoff)
        rng = MersenneTwister(7)
        atoms = [
            up(1), up(2), dn(1), dn(2), up(1)', up(2)', dn(1)', dn(2)',
            S(1, :+), S(1, :-), S(1, :z), S(2, :+), S(2, :-), S(2, :z),
        ]
        for _ in 1:30
            op = sum(randn(rng) * prod(rand(rng, atoms, rand(rng, 1:5))) for _ in 1:3)
            @test mat(op) ≈ mat(normal_order(op)) atol = 1e-10
        end
    end

    @testset "Hubbard chain against ladder operators" begin
        ps = QHP.ParticleSector(QHP.Fermion(:up), QHP.Fermion(:dn))
        site = QHP.ParticleSite([QHP.ParticleState(ps, "$u$d", [u, d]) for u in 0:1 for d in 0:1])
        n = 4
        hs = QHP.ParticleHilbertSpace([site for _ in 1:n])
        hsr = represent(hs)

        h1 = sum(
            -(s(i)' * s(mod1(i + 1, n)) + s(mod1(i + 1, n))' * s(i)) for i in 1:n for s in (up, dn)
        ) + 4 * sum(up(i)' * up(i) * dn(i)' * dn(i) for i in 1:n)

        cd(p, i) = QHP.ParticleLadderUnit(ps, p, i, QHP.CREATION)
        c(p, i) = QHP.ParticleLadderUnit(ps, p, i, QHP.ANNIHILATION)
        h2 = sum(
            -1 * (cd(p, i) * c(p, mod1(i + 1, n)) + cd(p, mod1(i + 1, n)) * c(p, i)) for i in 1:n for p in 1:2
        ) + 4 * sum(cd(1, i) * c(1, i) * cd(2, i) * c(2, i) for i in 1:n)

        m1 = Matrix(represent(hsr, lower(h1, hs)))
        m2 = Matrix(represent(hsr, QHP.make_projector_operator(h2)))
        @test m1 ≈ m2
        @test ishermitian(m1)
    end

    @testset "labels and errors" begin
        ps = QHP.ParticleSector(QHP.Fermion(:c), QHP.Spin(:S, 1))
        site = QHP.ParticleSite([QHP.ParticleState(ps, "$f$s", [f, s]) for f in 0:1 for s in 0:1])
        hs = QHP.ParticleHilbertSpace([site, site, site])
        c, S, f = fermion(:c), spin(:S), fermion(:f)
        index = Dict(:a => 1, :b => 2, :c => 3)
        bylabel = lower(c(:a)' * c(:c) + S(:b, :z), hs; site=(s, l) -> index[l])
        @test bylabel == lower(c(1)' * c(3) + S(2, :z), hs)
        @test_throws ArgumentError lower(c(:a), hs)
        @test_throws ArgumentError lower(f(1), hs)
        @test_throws ArgumentError lower(c(4), hs)
        @test_throws ArgumentError lower(boson(:c)(1), hs)
        @test iszero(lower(zero(c(1)), hs))
        # spin 1/2: Sᶻ² = 1/4
        hsr = represent(hs)
        @test Matrix(represent(hsr, lower(S(1, :z)^2, hs))) ≈ I(dimension(hsr)) / 4
    end
end
