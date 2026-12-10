using QuantumHamiltonian: represent, dimension, get_basis_list
import QuantumHamiltonian as QH
import QuantumHamiltonianParticle as QHP

@testset "spin spaces and sectors" begin
    S = spin(:S); c = fermion(:c)
    heis(i, j) = sum(S(i, a) * S(j, a) for a in (:x, :y, :z))

    @testset "lower to HilbertSpace (spin $s)" for s in (1 // 2, 1)
        (hs, sop) = QH.Toolkit.spin_system(3, s)
        hsr = represent(hs)
        mat(op) = Matrix(represent(hsr, op))
        h = heis(1, 2) + heis(2, 3) + 0.3 * S(1, :z) * S(1, :z)
        ref = sum(sop(1, a) * sop(2, a) + sop(2, a) * sop(3, a) for a in (:x, :y, :z)) + 0.3 * sop(1, :z) * sop(1, :z)
        @test mat(lower(h, hs)) ≈ mat(ref)
        @test mat(lower(S(2, :+), hs)) ≈ mat(sop(2, :+))
        @test mat(lower(commutator(S(1, :+), S(1, :-)), hs)) ≈ mat(lower(2 * S(1, :z), hs))
        @test mat(lower(sum(S(1, a)^2 for a in (:x, :y, :z)), hs)) ≈ s * (s + 1) * I(dimension(hsr))
        @test eltype(mat(lower(h, hs))) <: Real
        @test eltype(mat(lower(im * S(1, :z), hs))) <: Complex
        @test mat(lower(S(:a, :z) + S(:b, :z), hs; site=(sp, l) -> l == :a ? 1 : 3)) ≈ mat(sop(1, :z) + sop(3, :z))
        @test_throws ArgumentError lower(S(:a, :z), hs)
        @test_throws ArgumentError lower(S(4, :z), hs)
        @test_throws ArgumentError lower(c(1)' * c(1), hs)
        @test_throws ArgumentError lower(S(1, :z) * S(2, :z), hs; site=(sp, l) -> 1)
        @test_throws ArgumentError lower(spin(:T; magnitude=3 // 2)(1, :z), hs)
        t = spin(:T; magnitude=s)
        @test mat(lower(t(1, :z), hs)) ≈ mat(sop(1, :z))
        @test iszero(mat(lower(zero(h), hs)))
        @test mat(lower(S(1, :+), ModeBinding(hs; site=(sp, l) -> l + 1))) ≈ mat(sop(2, :+))
    end

    @testset "sectors" begin
        (hs, sop) = QH.Toolkit.spin_system(4, 1 // 2)
        full = represent(hs)
        sz = sum(S(i, :z) for i in 1:4)
        b0 = constrained_basis(hs, sz => 0)
        b1 = constrained_basis(full, sz => 1)
        @test length(b0) == 6 && length(b1) == 4 && issorted(b0)
        @test isempty(constrained_basis(hs, sz => 0.5))
        @test length(constrained_basis(hs, sz => 0, S(1, :z) => 0.5)) == 3
        @test length(constrained_basis(hs, lower(sz, hs) => 0)) == 6
        @test_throws ArgumentError constrained_basis(hs, S(1, :+) + S(1, :-) => 0)
        r0 = represent(hs, b0); r1 = represent(hs, b1)
        h = sum(heis(i, mod1(i + 1, 4)) for i in 1:4)
        m00 = sector_matrix(h, r0, r0)
        @test size(m00) == (6, 6) && ishermitian(Matrix(m00))
        @test minimum(eigvals(Hermitian(Matrix(m00)))) ≈ -2
        # S⁺ takes the Sz = 0 sector into the Sz = 1 sector
        m10 = sector_matrix(S(1, :+), r1, r0)
        @test size(m10) == (4, 6)
        mfull = sector_matrix(S(1, :+), full, full; T=Float64)
        idx(b) = [findfirst(==(x), get_basis_list(full)) for x in b]
        @test Matrix(m10) ≈ Matrix(mfull)[idx(b1), idx(b0)]
        @test iszero(sector_matrix(S(1, :+), r0, r0))
        @test eltype(mfull) == Float64
        @test sector_matrix(lower(S(1, :+), hs), r1, r0) == m10
        # equality on a subspace only
        @test isequivalent(sz, 0 * sz, r0)
        @test !isequivalent(sz, 0 * sz, r1)
        @test !isequivalent(sz, 0 * sz)
    end

    @testset "particle spaces" begin
        f = fermion(:f); up = fermion(:up); dn = fermion(:dn)
        ps = QHP.ParticleSector(QHP.Fermion(:up), QHP.Fermion(:dn))
        site = QHP.ParticleSite([QHP.ParticleState(ps, "$u$d", [u, d]) for u in 0:1 for d in 0:1])
        hs = QHP.ParticleHilbertSpace([site, site, site])
        hsr = represent(hs)
        D = dimension(hsr)
        mat(op; kw...) = Matrix(represent(hsr, lower(op, hs; kw...)))
        mode(sp, l) = (l[2] == :↑ ? :up : :dn, l[1])
        g(i, σ) = f((i, σ))

        # spin carried by the label
        hop = sum(g(i, σ)' * g(i + 1, σ) + g(i + 1, σ)' * g(i, σ) for i in 1:2 for σ in (:↑, :↓))
        ref = sum(x(i)' * x(i + 1) + x(i + 1)' * x(i) for i in 1:2 for x in (up, dn))
        @test mat(hop; mode=mode) ≈ mat(ref)
        @test mat(g(1, :↑)' * g(2, :↓); mode=mode) ≈ mat(up(1)' * dn(2))
        @test Matrix(represent(hsr, lower(hop, ModeBinding(hs; mode=mode)))) ≈ mat(ref)
        @test_throws ArgumentError lower(hop, hs)
        @test_throws ArgumentError lower(hop, hs; mode=mode, site=(sp, l) -> 1)
        @test_throws ArgumentError lower(g(1, :↑)' * g(2, :↑), hs; mode=(sp, l) -> (:up, 1))
        @test_throws ArgumentError lower(g(1, :↑), hs; mode=(sp, l) -> (:zz, 1))
        @test_throws ArgumentError lower(g(1, :↑), hs; mode=(sp, l) -> (:up, 4))
        @test_throws ArgumentError lower(up(1), hs; fermion_sign=:other)
        @test_throws ArgumentError lower(majorana(:γ)(1), hs)
        @test_throws ArgumentError lower(boson(:up)(1), hs)

        # element type
        @test eltype(mat(ref)) <: Real
        @test eltype(mat(im * ref)) <: Complex
        @test eltype(mat(ref; eltype=ComplexF64)) == ComplexF64
        @test eltype(mat((1.0 + 0im) * ref)) <: Real

        # sign conventions
        ac(x, y; kw...) = mat(x; kw...) * mat(y; kw...) + mat(y; kw...) * mat(x; kw...)
        cm(x, y; kw...) = mat(x; kw...) * mat(y; kw...) - mat(y; kw...) * mat(x; kw...)
        @test iszero(ac(up(1), dn(2)'))
        @test !iszero(cm(up(1), dn(2)'))
        @test iszero(cm(up(1), dn(2)'; fermion_sign=:species))
        @test iszero(ac(up(1), up(2)'; fermion_sign=:species))
        @test ac(dn(2), dn(2)'; fermion_sign=:species) == I(D)
        # number-conserving within each species: same matrix either way
        @test mat(ref; fermion_sign=:species) ≈ mat(ref)
        @test mat(up(1)' * up(1) * dn(1)' * dn(1); fermion_sign=:species) ≈ mat(up(1)' * up(1) * dn(1)' * dn(1))

        # sectors and constraints
        nop(i) = up(i)' * up(i) + dn(i)' * dn(i)
        ntot = sum(nop(i) for i in 1:3)
        r2 = represent(hs, constrained_basis(hs, ntot => 2))
        r3 = represent(hs, constrained_basis(hs, ntot => 3))
        @test dimension(r2) == binomial(6, 2) && dimension(r3) == binomial(6, 3)
        m = sector_matrix(up(2)', r3, r2; T=Float64)
        @test size(m) == (20, 15)
        @test Matrix(m' * m) ≈ Matrix(sector_matrix(up(2) * up(2)', r2, r2; T=Float64))
        @test Matrix(sector_matrix(g(2, :↑)', r3, r2; T=Float64, mode=mode)) == Matrix(m)

        # Abrikosov fermions: spin-1/2 algebra on the singly occupied subspace only
        phys = represent(hs, constrained_basis(hs, (nop(i) => 1 for i in 1:3)...))
        @test dimension(phys) == 8
        sp(i) = up(i)' * dn(i); sm(i) = dn(i)' * up(i)
        sz(i) = (up(i)' * up(i) - dn(i)' * dn(i)) / 2
        s2 = sz(1) * sz(1) + (sp(1) * sm(1) + sm(1) * sp(1)) / 2
        @test isequivalent(s2, 0.75 * one(s2), phys)
        @test !isequivalent(s2, 0.75 * one(s2), hsr)
        @test isequivalent(commutator(sp(1), sm(1)), 2 * sz(1), hsr)

        # a site that cannot hold a species
        siteup = QHP.ParticleSite([QHP.ParticleState(ps, "$u", [u, 0]) for u in 0:1])
        hs2 = QHP.ParticleHilbertSpace([site, siteup])
        @test_throws ArgumentError lower(dn(2)' * dn(2), hs2)
        @test lower(up(2)' * dn(1), hs2) isa QHP.ParticleProjectorSumOperator

        # spin magnitude against the space
        pss = QHP.ParticleSector(QHP.Spin(:S, 2))
        hss = QHP.ParticleHilbertSpace([QHP.ParticleSite([QHP.ParticleState(pss, "$k", [k]) for k in 0:2])])
        @test lower(spin(:S; magnitude=1)(1, :z), hss) isa QHP.ParticleProjectorSumOperator
        @test_throws ArgumentError lower(spin(:S; magnitude=1 // 2)(1, :z), hss)
    end
end
