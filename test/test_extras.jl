@testset "extras" begin
    c = fermion(:c); d = fermion(:d); b = boson(:b); S = spin(:S)
    n(i) = c(i)' * c(i)

    @testset "term access" begin
        x = 2 * n(1) + 3 * c(1)' * c(2) + 5
        @test coefficient(x, c(1)' * c(2)) == 3
        @test coefficient(x, c(2)' * c(1)) == 0
        @test constant(x) == 5
        @test terms(x)[Generator{Int}[]] == 5
        @test_throws Exception (terms(x)[Generator{Int}[]] = 1)
        @test length(sortedterms(x)) == 3
        @test first(sortedterms(x)) == (Generator{Int}[] => 5)
        @test filter((fs, v) -> length(fs) == 2, x) == x - 5
        @test map_coefficients(v -> 2v, x) == 2x
        sd = split_degree(x)
        @test sd[0] == 5 * one(x) && sd[2] == x - 5
        y = im * c(1)' * c(2)
        @test hermitian_part(y) == (y + y') / 2
        @test antihermitian_part(y) == (y - y') / 2
        @test real(y) == zero(y) && imag(y) == c(1)' * c(2)
        @test isreal(x) && !isreal(y)
        @test conj(y) == -y
        @test -x == (-1) * x
        @test 1 - n(1) == -(n(1) - 1)
        @test x // 2 == (1 // 2) * x
        @test copy(x) == x && copy(x) !== x
        @test hash(copy(x)) == hash(x)
        @test isequal(NaN * n(1), NaN * n(1))
        @test zero(x) == 0 && x - x == 0 && one(x) == 1 && x != 5
        @test x * I == x
        @test nested_commutator(n(1), c(1)', 2) == commutator(n(1), commutator(n(1), c(1)'))
        @test nested_commutator(n(1), c(1)', 0) == c(1)'
        acc = zero(x)
        add!(acc, n(1)); add!(acc, n(1), 2)
        @test acc == 3 * n(1)
        @test sum([n(1), n(2), n(1)]) == 2 * n(1) + n(2)
        @test Operator{Int, Float64}([[c(1).terms |> keys |> first; ] => 1, Generator{Int}[] => 2]) == c(1) + 2.0
        z = convert(Operator{Int, ComplexF64}, x)
        @test z == x && typeof(z) == Operator{Int, ComplexF64}
        # labels of different types
        w = c(1)' * c(:a)
        @test degree(w) == 2
        @test_throws ArgumentError normal_order(c(:a) * c(1))
        m = map_labels((s, l) -> (l, 0), x)
        @test typeof(m) == Operator{Tuple{Int, Int}, Int}
        @test coefficient(m, c((1, 0))' * c((2, 0))) == 3
        # abstract coefficient type
        a = Operator{Int, Number}(x)
        @test -a == -x && conj(a) == x && real(a) == x
        @test isapprox(n(1), n(1) + 1e-12 * n(2); atol=1e-9)
        @test !isapprox(n(1), n(1) + 1e-3 * n(2); atol=1e-9)
        @test n(1) ≈ 1 - c(1) * c(1)'
        @test (x .* [1, 2])[2] == 2x
    end

    @testset "printing" begin
        @test sprint(show, 1 - n(1)) == "1 - c†(1) c(1)"
        @test sprint(show, -n(1)) == "-c†(1) c(1)"
        @test sprint(show, (1 // 2) * n(1) - 2.5 * c(2)) == "-2.5 c(2) + 0.5 c†(1) c(1)"
        @test sprint(show, 3 - (1 // 2) * n(1)) == "(3//1) - (1//2) c†(1) c(1)"
        @test sprint(show, (1 + 2im) * c(1)) == "(1 + 2im) c(1)"
        @test sprint(show, zero(n(1))) == "0"
        @test sprint(show, MIME("text/latex"), n(1) - (1 // 2) * S(2, :z)) ==
            "\$-\\frac{1}{2} S^{z}_{2} + c^{\\dagger}_{1} c_{1}\$"
        @test showable(MIME("text/latex"), n(1))
        @test occursin("c†(1)", sprint(show, c(1)' * c(:a)))   # labels that cannot be compared
    end

    @testset "worklist ordering" begin
        t = @elapsed x = normal_order(b(1)^8 * (b(1)')^8)
        @test constant(x) == factorial(8)
        @test coefficient(x, (b(1)')^8 * b(1)^8) == 1
        @test t < 20
        t = @elapsed y = normal_order(S(1, :+)^6 * S(1, :-)^6)
        @test isnormalordered(y) && t < 20
        # same result as the generic path on a mixed product
        w = b(1) * b(2)' * b(1)' * b(1) * b(2) * b(1)'
        @test isequivalent(normal_order(w), w)
        @test isnormalordered(normal_order(w))
    end

    @testset "majorana" begin
        g = majorana(:γ)
        @test ismajorana(g) && !isfermion(g)
        @test g(1)' == g(1)
        @test isequivalent(g(1) * g(1), 1)
        @test isequivalent(g(1) * g(2), -g(2) * g(1))
        @test isequivalent(g(1) * c(1), -c(1) * g(1))
        @test isequivalent(g(1) * c(1)', -c(1)' * g(1))
        @test isequivalent(g(1) * b(1), b(1) * g(1))
        @test isequivalent(g(2) * g(1) * g(2) * g(1), -1)
        @test ishermitian(im * g(1) * g(2))
        @test fermion_parity(g(1) * g(2)) == 1 && fermion_parity(g(1)) == -1
        @test_throws ArgumentError Generator(g, QOA.CREATION, 1)
        pairing(s, l) = (c, (l + 1) ÷ 2, isodd(l) ? 1 : 2)
        @test isequivalent(majorana_to_fermion(im * g(1) * g(2), pairing), 2 * n(1) - 1)
        @test isequivalent(majorana_to_fermion(g(3), pairing), c(2) + c(2)')
        @test isequivalent(majorana_to_fermion(g(4), pairing), -im * (c(2) - c(2)'))
        @test_throws ArgumentError majorana_to_fermion(g(1) * g(2), (s, l) -> (c, 1, 1))
        @test_throws ArgumentError majorana_to_fermion(g(1) * c(1), pairing)
        @test_throws ArgumentError majorana_to_fermion(g(1), (s, l) -> (b, 1, 1))
        @test_throws ArgumentError charge((s, l) -> 1, [first(keys(terms(g(1))))[1]])
    end

    @testset "spin one half" begin
        s = spin(:s; magnitude=1 // 2)
        @test s != spin(:s) && s.twice_spin == 1
        @test isequivalent(s(1, :-) * s(1, :+) + s(1, :+) * s(1, :-), 1)
        @test normal_order(s(1, :-) * s(1, :+) + s(1, :+) * s(1, :-)) == one(s(1, :z))
        @test_throws ArgumentError normal_order(s(1, :z) * s(1, :z))
        @test normal_order((1 // 1) * s(1, :z) * s(1, :z)) == (1 // 4) * one(s(1, :z))
        @test iszero(normal_order(s(1, :+) * s(1, :+)))
        @test isequivalent(sum(s(1, a) * s(1, a) for a in (:x, :y, :z)), 3 / 4; rtol=1e-12)
        # an unspecified spin has none of these
        @test !iszero(normal_order(S(1, :+) * S(1, :+)))
        # against 2×2 matrices
        mats = Dict(QOA.RAISING => [0.0 1; 0 0], QOA.LOWERING => [0.0 0; 1 0], QOA.ZCOMPONENT => [0.5 0; 0 -0.5])
        function evaluate(op)
            out = zeros(4, 4)
            for (fs, v) in terms(op)
                m1 = Matrix(1.0I, 2, 2); m2 = Matrix(1.0I, 2, 2)
                for f in fs
                    f.label == 1 ? (m1 = m1 * mats[f.kind]) : (m2 = m2 * mats[f.kind])
                end
                out += v * kron(m1, m2)
            end
            return out
        end
        rng = MersenneTwister(11)
        atoms = [s(i, a) for i in 1:2 for a in (:+, :-, :z)]
        for _ in 1:60
            w = prod(rand(rng, atoms) for _ in 1:rand(rng, 1:6))
            x = normal_order(1.0 * w)
            @test evaluate(x) ≈ evaluate(1.0 * w)
            @test isnormalordered(x)
            @test all(length(fs) <= 2 for (fs, _) in terms(x))
        end
    end

    @testset "charges" begin
        q(s, l) = 1
        sz(s, l) = s == c ? 1 // 2 : -1 // 2
        @test charge(q, first(keys(terms(c(1)' * c(2)' * c(3))))) == 1
        @test charges(q, c(1)' + c(1) + n(1)) == Set([1, -1, 0])
        @test conserves(q, n(1) + c(1)' * d(1)) && !conserves(q, c(1) * d(1))
        @test !conserves(sz, c(1)' * d(1))
        @test conserves(q, S(1, :z)) && charges(q, S(1, :+) + S(1, :-)) == Set([1, -1])
        sc = split_charge(q, c(1)' + c(2)' + n(1) + c(1))
        @test sc[1] == c(1)' + c(2)' && sc[0] == n(1) && sc[-1] == c(1)
        @test fermion_parity(n(1) + c(1) * c(2)) == 1
        @test fermion_parity(c(1) * b(1)) == -1
        @test fermion_parity(n(1) + c(1)) === nothing
        @test fermion_parity(zero(n(1))) == 1
    end

    @testset "wick" begin
        @test vacuum_expectation(c(1) * c(1)') == 1
        @test vacuum_expectation(n(1)) == 0
        @test vacuum_expectation(b(1)^2 * (b(1)')^2) == 2
        @test vacuum_expectation(c(1) * b(1) * c(1)' * b(1)') == 1
        @test_throws ArgumentError vacuum_expectation(S(1, :z))
        rng = MersenneTwister(3)
        atoms = [c(1), c(2), c(1)', c(2)', b(1), b(1)', b(2), b(2)']
        for _ in 1:40
            w = prod(rand(rng, atoms) for _ in 1:rand(rng, 1:6))
            @test vacuum_expectation(w) == constant(normal_order(w))
        end
        A = randn(rng, ComplexF64, 3, 3); rho = (A + A') / 2
        K = randn(rng, ComplexF64, 3, 3); kap = K - transpose(K)
        st = GaussianState(; rho=(x, y) -> x[1] == y[1] ? rho[x[2], y[2]] : 0, kappa=(x, y) -> x[1] == y[1] ? kap[x[2], y[2]] : 0)
        @test expectation(n(1), st) ≈ rho[1, 1]
        @test expectation(c(1)' * c(2), st) ≈ rho[1, 2]
        @test expectation(c(1) * c(2)', st) ≈ -rho[2, 1]
        @test expectation(c(1) * c(2), st) ≈ kap[1, 2]
        @test expectation(c(1)' * c(2)', st) ≈ conj(kap[2, 1])
        @test expectation(n(1) * n(2), st) ≈ rho[1, 1] * rho[2, 2] - rho[1, 2] * rho[2, 1] - conj(kap[2, 1]) * kap[1, 2]
        @test expectation(c(1), st) == 0
        @test expectation(n(1) * d(1)' * d(1), st) ≈ rho[1, 1]^2
        for x in (n(1) * n(2), c(1)' * c(2)' * c(3) * c(1) + 0.3 * n(2), n(1) * n(2) * n(3), n(1) * d(2)' * d(3) + 2)
            mf = meanfield(x, st)
            @test degree(mf) <= 2
            @test expectation(mf, st) ≈ expectation(x, st)
        end
        # Hartree-Fock of n1 n2 without pairing
        st0 = GaussianState(; rho=(x, y) -> rho[x[2], y[2]])
        @test isequivalent(
            meanfield(n(1) * n(2), st0),
            rho[1, 1] * n(2) + rho[2, 2] * n(1) - rho[1, 2] * c(2)' * c(1) - rho[2, 1] * c(1)' * c(2)
            - (rho[1, 1] * rho[2, 2] - rho[1, 2] * rho[2, 1]);
            rtol=1e-12,
        )
        @test meanfield(n(1) + 2, st) == n(1) + 2
        @test_throws ArgumentError meanfield(c(1)' * c(2) * c(3), st)
        @test_throws ArgumentError meanfield(S(1, :z) * S(2, :z) * n(1) * n(2), st)
        stb = GaussianState(; rho=(x, y) -> x == y ? 0.5 : 0.0)
        @test expectation(b(1) * b(1)', stb) ≈ 1.5
        @test expectation(b(1)' * b(1)' * b(1) * b(1), stb) ≈ 0.5
        g = majorana(:γ)
        @test_throws ArgumentError expectation(g(1) * g(2), st)
        stm = GaussianState((x, y) -> x == y ? 1 : x.label < y.label ? im : -im)
        @test expectation(g(1) * g(2), stm) == im
        @test expectation(g(1) * g(2) * g(3) * g(4), stm) == im * im - im * im + im * im
    end

    @testset "transform" begin
        ph = x -> transform(g -> Operator(g'), x)
        @test isequivalent(ph(n(1)), 1 - n(1))
        @test transform(g -> g', c(1)' * c(2)) == c(1) * c(2)'
        @test ph(c(1)' * c(2))  == c(1) * c(2)'
        rot = x -> transform(x) do g
            g.label == 1 ? (c(1) + c(2)) / sqrt(2) : g.label == 2 ? (c(1) - c(2)) / sqrt(2) : Operator(g)
        end
        @test isequivalent(rot(c(1)' * c(2) + c(2)' * c(1)), n(1) - n(2); rtol=1e-12)
        @test isequivalent(rot(n(1) + n(2) + n(3)), n(1) + n(2) + n(3); rtol=1e-12)
        @test isinvariantunder(rot, n(1) + n(2); rtol=1e-12)
        @test !isinvariantunder(rot, n(1); rtol=1e-12)
        tr = x -> transform(g -> Operator(g), x; antilinear=true)
        @test tr(im * c(1)' * c(2)) == -im * c(1)' * c(2)
        flip = x -> transform(g -> g.kind == QOA.RAISING ? Operator(g') : -Operator(g), x)
        @test flip(S(1, :+) * S(2, :z)) == -S(1, :-) * S(2, :z)
        @test flip(S(1, :-)) == S(1, :+)
        @test_throws ArgumentError transform(g -> g.kind == QOA.ZCOMPONENT ? S(g.label, :+) : Operator(g), S(1, :z))
        @test transform(g -> 2, c(1)' * c(1)) == 4

        swap(s, l) = (s, l == 1 ? 2 : l == 2 ? 1 : l)
        @test map_modes(swap, c(1)' * c(2) + 2 * n(3)) == c(2)' * c(1) + 2 * n(3)
        @test map_modes((s, l) -> (s == c ? d : s, l), c(1)' * b(2)) == d(1)' * b(2)
        @test_throws ArgumentError map_modes((s, l) -> (s, 1), c(1)' * c(2))
        @test_throws ArgumentError map_modes((s, l) -> (b, l), c(1)' * c(2))
        @test map_labels((s, l) -> 1, c(1)' * c(2)) == n(1)      # map_labels may merge
        e = x -> x; sw = x -> map_modes(swap, x)
        @test symmetrize([e, sw], n(1)) == (n(1) + n(2)) // 2
        @test symmetrize([e, sw], 1.0 * n(1); characters=[1, -1]) == (n(1) - n(2)) / 2
        @test isinvariantunder(sw, symmetrize([e, sw], n(1) * n(3) + c(1)' * c(2)))
        @test_throws ArgumentError symmetrize([e, sw], n(1); characters=[1])
        @test_throws ArgumentError symmetrize([], n(1))
    end

    @testset "sitesplit" begin
        layout(s, l) = l
        r = sitesplit(c(2)' * c(1), layout)
        @test length(r) == 1 && r[1].coefficient == -1
        @test [p.first for p in r[1].factors] == [1, 2]
        @test Operator([r[1].factors[1].second => 1]) == c(1)
        r = sitesplit(b(2)' * b(1) * 3, layout)
        @test r[1].coefficient == 3
        r = sitesplit(c(3)' * c(1)' * c(3) * c(1) + 2, layout)
        @test r[1].coefficient == 2 && isempty(r[1].factors)
        @test r[2].coefficient == -1      # c†(3) c†(1) c(3) c(1) = -n(1) n(3)
        # the split product reproduces the term
        x = c(3)' * b(1) * c(1)' * c(2) * S(2, :z) * c(1) + 0.5 * c(2) * c(1)
        y = zero(x)
        for t in sitesplit(x, layout)
            fs = reduce(vcat, [p.second for p in t.factors]; init=eltype(keys(terms(x)))[])
            add!(y, Operator([fs => t.coefficient]))
        end
        @test isequivalent(x, y)
        @test all(issorted([p.first for p in t.factors]) for t in sitesplit(x, layout))
    end

    @testset "translation" begin
        f(x, R) = c((x, (R,)))
        a = f(:A, 0)' * f(:B, 1) + f(:B, 1)' * f(:A, 0) + 2 * f(:A, 0)' * f(:A, 0)
        a2 = f(:A, 5)' * f(:B, 6) + f(:B, -3)' * f(:A, -4) + 2 * f(:A, 7)' * f(:A, 7)
        @test translation_canonical(a) == translation_canonical(a2)
        @test translation_canonical(a) == a
        @test translation_canonical(a + 3) == translation_canonical(a2) + 3
        a3 = f(:A, 0)' * f(:B, 2) + f(:B, 2)' * f(:A, 0) + 2 * f(:A, 0)' * f(:A, 0)
        @test translation_canonical(a) != translation_canonical(a3)
        @test translation_canonical(c(3)' * c(4) - c(7)' * c(8); cell=(s, l) -> (l,), translate=(s, l, R) -> l + R[1]) == 0
        g(x, R) = c((x, R))
        @test translation_canonical(g(:A, (1, 2))' * g(:A, (0, 3))) == g(:A, (1, -1))' * g(:A, (0, 0))
    end
end
