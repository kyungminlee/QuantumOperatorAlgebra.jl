function _kind_suffix(k::GeneratorKind)
    return k == CREATION ? "†" : k == LOWERING ? "⁻" : k == RAISING ? "⁺" : k == ZCOMPONENT ? "ᶻ" : ""
end

function Base.show(io::IO, g::Generator)
    print(io, g.species.name, _kind_suffix(g.kind), "(")
    if g.label isa Tuple
        join(io, (repr(x) for x in g.label), ",")
    else
        show(io, g.label)
    end
    print(io, ")")
end

# (negative, magnitude string) for a coefficient; the magnitude string is
# empty when it is one and can be dropped in front of a product.
function _coefficient_parts(c::Number, latex::Bool)
    if c isa Real && !isnan(c)
        neg = c < 0
        m = neg ? -c : c
        isone(m) && return (neg, "")
        if m isa Rational
            s = latex ? "\\frac{$(numerator(m))}{$(denominator(m))}" : "(" * string(m) * ")"
            return (neg, s)
        end
        return (neg, string(m))
    end
    return (false, latex ? "\\left(" * string(c) * "\\right)" : "(" * string(c) * ")")
end

function _latex(g::Generator)
    k = g.kind
    sup = k == CREATION ? "^{\\dagger}" : k == LOWERING ? "^{-}" : k == RAISING ? "^{+}" : k == ZCOMPONENT ? "^{z}" : ""
    lab = g.label isa Tuple ? join((string(x) for x in g.label), ",") : string(g.label)
    return string(g.species.name) * sup * "_{" * lab * "}"
end

function _show_terms(io::IO, op::Operator, latex::Bool)
    if iszero(op)
        print(io, "0")
        return
    end
    for (i, (fs, c)) in enumerate(sortedterms(op))
        (neg, mag) = _coefficient_parts(c, latex)
        if i == 1
            neg && print(io, "-")
        else
            print(io, neg ? " - " : " + ")
        end
        body = join((latex ? _latex(g) : sprint(show, g) for g in fs), " ")
        if isempty(body)
            print(io, isempty(mag) ? "1" : mag)
        else
            isempty(mag) || print(io, mag, " ")
            print(io, body)
        end
    end
end

Base.show(io::IO, op::Operator) = _show_terms(io, op, false)
function Base.show(io::IO, ::MIME"text/latex", op::Operator)
    print(io, "\$")
    _show_terms(io, op, true)
    print(io, "\$")
end
