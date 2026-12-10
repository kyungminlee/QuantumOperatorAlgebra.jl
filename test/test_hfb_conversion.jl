using Test
using LinearAlgebra
using QuantumOperatorAlgebra
import HartreeFockBogoliubov as HFBPkg
using HartreeFockBogoliubov: make_unitcell, addorbital!, FractCoord
using HartreeFockBogoliubov: Spec, HFB

const QOA_ = QuantumOperatorAlgebra

termkey(t::Spec.HoppingDiagonal) = (:hd, t.amplitude, t.i, t.Ri)
termkey(t::Spec.HoppingOffdiagonal) = (:ho, t.amplitude, t.i, t.j, t.Rj - t.Ri)
termkey(t::Spec.InteractionDiagonal) = (:id, t.amplitude, t.i, t.j, t.Rj - t.Ri)
termkey(t::Spec.InteractionOffdiagonal) =
    (:io, t.amplitude, t.i, t.j, t.k, t.l, t.Rj - t.Ri, t.Rk - t.Ri, t.Rl - t.Ri)
termset(ham) = Set(Any[
    termkey.(ham.hoppings_diagonal)...,
    termkey.(ham.hoppings_offdiagonal)...,
    termkey.(ham.interactions_diagonal)...,
    termkey.(ham.interactions_offdiagonal)...,
])
meanfieldkey(t) = (t.amplitude, t.target, t.source, t isa HFB.HoppingMeanField ? t.star : t.negate)

@testset "HartreeFockBogoliubov conversion" begin
    @testset "extended Hubbard model, square lattice" begin
        uc = make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
        addorbital!(uc, :UP, FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc, :DN, FractCoord([0, 0], [0.0, 0.0]))
        (μ, t, U, V) = (0.3, 1.0, -4.0, 0.7)

        ref = Spec.FullHamiltonian(uc)
        for sp in [:UP, :DN]
            Spec.addhopping!(ref, Spec.hoppingbycarte(uc, -μ, sp, [0.0, 0.0]))
            Spec.addhopping!(ref, Spec.hoppingbycarte(uc, -t, sp, sp, [0.0, 0.0], [1.0, 0.0]))
            Spec.addhopping!(ref, Spec.hoppingbycarte(uc, -t, sp, sp, [0.0, 0.0], [0.0, 1.0]))
        end
        Spec.addinteraction!(ref, Spec.interactionbycarte(uc, U, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
        for sp1 in [:UP, :DN], sp2 in [:UP, :DN]
            Spec.addinteraction!(ref, Spec.interactionbycarte(uc, V, sp1, sp2, [0.0, 0.0], [1.0, 0.0]))
            Spec.addinteraction!(ref, Spec.interactionbycarte(uc, V, sp1, sp2, [0.0, 0.0], [0.0, 1.0]))
        end

        # pen and paper: density-density written with number operators
        c = fermion(:c)
        n(s, R) = c((s, R))' * c((s, R))
        o = (0, 0)
        op = zero(n(:UP, o)) * 1.0
        for s in [:UP, :DN]
            op += -μ * n(s, o)
            for R in [(1, 0), (0, 1)]
                hop = -t * c((s, o))' * c((s, R))
                op += hop + hop'
            end
        end
        op += U * n(:UP, o) * n(:DN, o)
        for s1 in [:UP, :DN], s2 in [:UP, :DN], R in [(1, 0), (0, 1)]
            op += V * n(s1, o) * n(s2, R)
        end

        ham = Spec.FullHamiltonian(op, uc)
        @test ham isa Spec.FullHamiltonian{Symbol}
        @test termset(ham) == termset(ref)
        @test length(ham.hoppings_offdiagonal) == length(ref.hoppings_offdiagonal)
        @test length(ham.interactions_diagonal) == length(ref.interactions_diagonal)

        # the mean-field decoupling derived from both is the same
        (m1, m2) = (HFB.HFBHamiltonian(ham), HFB.HFBHamiltonian(ref))
        @test Set(meanfieldkey.(m1.particle_hole_interactions)) ==
              Set(meanfieldkey.(m2.particle_hole_interactions))
        @test Set(meanfieldkey.(m1.particle_particle_interactions)) ==
              Set(meanfieldkey.(m2.particle_particle_interactions))

        # and back
        @test isequivalent(Operator(ham; species=c), op)
        @test isequivalent(Operator(ref; species=c), op)
    end

    @testset "off-diagonal interactions and signs" begin
        uc = make_unitcell(1.0; OrbitalType=String)
        for name in ["a", "b", "c", "d"]
            addorbital!(uc, name, FractCoord([0], [0.0]))
        end
        f = fermion(:f)
        cd(x, R=0) = f((x, (R,)))'
        cc(x, R=0) = f((x, (R,)))
        J = 0.3 + 0.4im

        # pair hopping, written in a deliberately awkward order
        x = J * cd("b") * cc("c", 1) * cd("a") * cc("d", 2)
        op = x + x'
        ham = Spec.FullHamiltonian(op, uc)
        @test isempty(ham.hoppings_diagonal) && isempty(ham.hoppings_offdiagonal)
        @test isempty(ham.interactions_diagonal)
        @test length(ham.interactions_offdiagonal) == 1
        ref = Spec.FullHamiltonian(uc)
        # b† c a† d = - b† a† c d = b† a† d c  ->  U=J, (i,j,l,k) = (b,a,d,c)
        Spec.addinteraction!(ref, Spec.InteractionOffdiagonal(J, 2, 1, 3, 4, [0], [0], [1], [2]))
        @test termset(ham) == termset(ref)
        @test isequivalent(Operator(ham; species=f), op)

        # exchange term  c†(a) c(b) c†(b,1) c(a,1) + h.c.  round trip
        y = 0.5 * cd("a") * cc("b") * cd("b", 1) * cc("a", 1)
        op2 = op + y + y' + 0.25 * cd("a") * cc("a")
        @test isequivalent(Operator(Spec.FullHamiltonian(op2, uc); species=f), op2)

        # home-cell labels and a custom label map
        g = fermion(:g)
        op3 = 2.0 * g("a")' * g("a") + (g("a")' * g("b") + g("b")' * g("a"))
        h3 = Spec.FullHamiltonian(op3, uc)
        @test termset(h3) == Set(Any[(:hd, 2.0, 1, [0]), (:ho, 1.0, 1, 2, [0])])
        op4 = 2.0 * g(1)' * g(1) + (g(1)' * g(12) + g(12)' * g(1))
        h4 = Spec.FullHamiltonian(op4, uc; orbital=(s, l) -> (["a", "b", "c", "d"][mod(l, 10)], [div(l, 10)]))
        @test termset(h4) == Set(Any[(:hd, 2.0, 1, [0]), (:ho, 1.0, 1, 2, [1])])
    end

    @testset "mixed label forms" begin
        uc = make_unitcell(1.0; OrbitalType=String)
        addorbital!(uc, "A", FractCoord([0], [0.0]))
        c = fermion(:c)
        nA(x) = c(x)' * c(x)
        mixed = nA("A") * nA(("A", (1,))) + c("A")' * c(("A", (1,))) + c(("A", (1,)))' * c("A")
        full = map_labels((s, l) -> l isa String ? (l, (0,)) : l, mixed)
        @test termset(Spec.FullHamiltonian(mixed, uc)) == termset(Spec.FullHamiltonian(full, uc))
        @test length(termset(Spec.FullHamiltonian(mixed, uc))) == 2
        back = QuantumOperatorAlgebra.Operator(Spec.FullHamiltonian(mixed, uc))
        @test isequivalent(back, full)
    end

    @testset "pairing" begin
        uc = make_unitcell(1.0; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0], [0.0]))
        addorbital!(uc, :B, FractCoord([0], [0.0]))
        c = fermion(:c)
        at(x, R) = c((x, (R,)))
        Δ = 0.3 + 0.2im
        x = Δ * at(:A, 0)' * at(:B, 1)'
        op = x + x' + 0.5 * (at(:A, 0)' * at(:A, 0))
        ham = Spec.FullHamiltonian(op, uc)
        @test length(ham.pairings) == 1 && length(ham.hoppings_diagonal) == 1
        p = ham.pairings[1]
        @test (p.i, p.j, p.Rj - p.Ri) == (1, 2, [1]) && p.amplitude ≈ Δ
        @test isequivalent(QuantumOperatorAlgebra.Operator(ham), op)
        # written in the other order: c†(B) c†(A) = -c†(A) c†(B)
        y = Δ * at(:B, 1)' * at(:A, 0)'
        ham2 = Spec.FullHamiltonian(y + y', uc)
        @test ham2.pairings[1].amplitude ≈ -Δ
        @test isequivalent(QuantumOperatorAlgebra.Operator(ham2), y + y')
        # same-orbital pairing across cells
        z = Δ * at(:A, 0)' * at(:A, 1)'
        ham3 = Spec.FullHamiltonian(z + z', uc)
        @test isequivalent(QuantumOperatorAlgebra.Operator(ham3), z + z')
    end

    @testset "errors" begin
        uc = make_unitcell(1.0; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0], [0.0]))
        addorbital!(uc, :B, FractCoord([0], [0.0]))
        c = fermion(:c); b = boson(:b); S = spin(:S)
        @test_throws ArgumentError Spec.FullHamiltonian(c(:A)' * c(:B), uc)                  # not Hermitian
        @test_throws ArgumentError Spec.FullHamiltonian(c(:A)' * c(:B)', uc)                 # pairing, not Hermitian
        let q = c(:A)' * c((:A, (1,)))' * c(:B)' * c(:B)   # quartic, not number conserving
            @test_throws ArgumentError Spec.FullHamiltonian(q + q', uc)
        end
        @test_throws ArgumentError Spec.FullHamiltonian(c(:A) * c(:A)', uc)                  # constant
        @test_throws ArgumentError Spec.FullHamiltonian(c(:Z)' * c(:Z), uc)                  # unknown orbital
        @test_throws ArgumentError Spec.FullHamiltonian(c((:A, (0, 0)))' * c((:A, (0, 0))), uc)
        @test_throws ArgumentError Spec.FullHamiltonian(b(:A)' * b(:A), uc)
        @test_throws ArgumentError Spec.FullHamiltonian(S(:A, :z), uc)
        n3(x, R) = c((x, (R,)))' * c((x, (R,)))
        @test_throws ArgumentError Spec.FullHamiltonian(n3(:A, 0) * n3(:B, 0) * n3(:A, 1), uc)  # six operators
        ham = Spec.FullHamiltonian(1.0 - c(:A) * c(:A)', uc)
        @test termset(ham) == Set(Any[(:hd, 1.0, 1, [0])])
    end
end
