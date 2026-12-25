# Semiclassical (mean-field) equations from an SLH triple. SLHQuantumSystems has no dynamics
# for nonlinear systems, so this is done here with SecondQuantizedAlgebra:
#   dX/dt = -i[X, H] + ½ Σ_j (L_j†[X, L_j] + [L_j†, X] L_j)          (supplement Eq. 4, vacuum inputs)
#   output amplitude  A_out = S·A_in + L  →  ⟨A_out⟩ = L  (inputs in vacuum; drives are in L)
# then normal order and replace every operator by its mean (a → α, a† → α*), Ref. [33].
using SecondQuantizedAlgebra
const SQA = SecondQuantizedAlgebra

# The Heisenberg drift of op, normal ordered (a QAdd)
function heisenberg_drift(slh, op)
    d = im * commutator(slh.H, op)
    for Lj in slh.L
        Lj isa SQA.QField || continue          # a c-number L_j commutes with everything
        d += (Lj' * commutator(op, Lj) + commutator(Lj', op) * Lj) / 2
    end
    return normal_order(d)
end

# A normal-ordered operator expression as a Symbolics expression, with each mode k
# replaced by z[k] (and its adjoint by conj(z[k])), z[k] = u[k] + i v[k].
function cnumber(q, z)
    q isa SQA.QField || return q
    q isa SQA.Op && (q = 1 * q)
    out = 0
    for (term, coeff) in q
        t = SQA.to_num(coeff)
        for op in term.ops
            k = only(acts_on(op))
            t *= SQA.is_destroy(op) ? z[k] : (SQA.is_create(op) ? conj(z[k]) : error("not a mode: $op"))
        end
        out += t
    end
    return out
end

"""
    meanfield(slh) → (rhs, outs, u, v)

The mean-field equations of every mode of `slh` (one per subspace, all FockSpace) as
Symbolics expressions in the real symbols `u[k]`, `v[k]` (mean field u + iv) and the
parameters of `slh`, and the mean output amplitudes ⟨A_out⟩ = L.
"""
function meanfield(slh)
    m = length(slh.subspaces)
    @variables u[1:m] v[1:m]
    u, v = collect(u), collect(v)
    z = u .+ im .* v
    ops = operators(slh)
    rhs = [cnumber(heisenberg_drift(slh, op), z) for op in ops]
    outs = [cnumber(Lj, z) for Lj in slh.L]
    return rhs, outs, u, v
end

# Real and imaginary parts of a Complex{Num} (or real) expression, simplified
reim_num(x::Complex) = (simplify(expand(real(x))), simplify(expand(imag(x))))
reim_num(x) = (simplify(expand(x)), Num(0))

"""
    numeric_meanfield(slh, values, drives) → f

Compile the mean-field equations of `slh` after substituting `values` (Dict of parameter =>
number). `drives` lists the (real, imaginary) parameter pairs of the coherent drives, which
stay arguments. Returns `f(z, α) → (dz/dt, ⟨A_out⟩)` for complex vectors z (one per mode)
and α (one per drive); outputs are in the order of `slh.outputs`.
"""
function numeric_meanfield(slh, values, drives)
    rhs, outs, u, v = meanfield(slh)
    dvars = [x for d in drives for x in d]
    sub(x) = Symbolics.substitute(x, values; fold = Val(true))
    parts(xs) = [p for x in xs for p in reim_num(x)]
    exprs = sub.(parts([rhs; outs]))
    args = [u; v; dvars]
    leftover = setdiff(Set(string.(Symbolics.get_variables(sum(exprs)))), Set(string.(args)))
    isempty(leftover) || error("parameters without values: $leftover")
    g = Symbolics.build_function(exprs, args; expression = Val(false))[1]
    m, nout = length(u), length(outs)
    function f(z, α)
        r = g([real.(z); imag.(z); [p for a in α for p in (real(a), imag(a))]])
        c = complex.(r[1:2:end], r[2:2:end])
        return c[1:m], c[m+1:m+nout]
    end
    return f
end
