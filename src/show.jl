function Base.show(io::IO, g::Generator)
    k = g.kind
    suffix = k == CREATION ? "†" : k == ANNIHILATION ? "" :
             k == LOWERING ? "⁻" : k == RAISING ? "⁺" : "ᶻ"
    print(io, g.species.name, suffix, "(")
    if g.label isa Tuple
        join(io, (repr(x) for x in g.label), ",")
    else
        show(io, g.label)
    end
    print(io, ")")
end

function Base.show(io::IO, op::Operator)
    if iszero(op)
        print(io, "0")
        return
    end
    items = [(length(fs), join((sprint(show, g) for g in fs), " "), c) for (fs, c) in op.terms]
    sort!(items; by=x -> (x[1], x[2]))
    for (i, (_, s, c)) in enumerate(items)
        i > 1 && print(io, " + ")
        cs = (c isa Real && !(c isa Rational)) ? string(c) : "(" * string(c) * ")"
        print(io, isempty(s) ? cs : (isone(c) ? s : cs * " " * s))
    end
end
