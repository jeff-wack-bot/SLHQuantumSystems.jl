# Zero-pole (Blaschke–Potapov) interpolation of a passive delay network, after
# Tabak & Mabuchi, EPJ Quantum Technology 3, 3 (2016), Sections 3, 6 and 9.
#
# Works on the data of a Breadboard `ScatteringSystem` (M1..M4 and delays, paper Eq. 8):
#
#     T(z) = M3 (E(-z) - M1)^-1 M2 + M4,    E(z) = diag(e^{-z τ_k})        (paper Eq. 10)
#
# Poles: det(E(-z) - M1) = 0 (equivalent to paper Eq. 11 away from z = ∞).
# Each simple pole p gives one Potapov factor
#
#     B(z) = I - v v' + v v' (z + p̄)/(z - p) = I + 2Re(p) v v' / (z - p)  (paper Eqs. 22, 40)
#
# which is the transfer function of one cavity mode with S = I, L = √κ v a,
# H = Δ a'a, κ = -2 Re p, Δ = -Im p (SLHQS convention, transfer at s = iω).
#
# No package code here: plain Julia + LinearAlgebra.

using LinearAlgebra

# ---------------------------------------------------------------------------
# Transfer function and the characteristic function, from M1..M4 and delays.
# Tuples are used so the same code serves a Breadboard ScatteringSystem and
# hand-built matrices.
# ---------------------------------------------------------------------------

netdata(sys) = (M1 = sys.M1, M2 = sys.M2, M3 = sys.M3, M4 = sys.M4, τ = sys.delays)

Tdelay(d, z) = d.M3 * ((Diagonal(exp.(z .* d.τ)) - d.M1) \ d.M2) + d.M4
charmat(d, z) = Diagonal(exp.(z .* d.τ)) - d.M1          # A(z) = E(-z) - M1
charfun(d, z) = det(charmat(d, z))
dcharmat(d, z) = Diagonal(d.τ .* exp.(z .* d.τ))        # A'(z)

# ---------------------------------------------------------------------------
# Pole finding.
#
# For commensurate delays τ_k = n_k T0, det(I - M1 E(z)) is a polynomial of degree
# Σ n_k in w = e^{-z T0} (paper Section 3.2). Its coefficients are obtained by
# sampling on the unit circle (an exact DFT for a polynomial of known degree);
# the roots come from the companion matrix, are mapped to z = -log(w)/T0 + 2πik/T0
# for every branch k that lands in the window, and are polished by Newton on
# det(E(-z) - M1).
# ---------------------------------------------------------------------------

function commensurate(τ; T0)
    n = round.(Int, τ ./ T0)
    maximum(abs.(n .* T0 .- τ)) < 1e-9 || error("delays $τ are not multiples of $T0")
    return n
end

function poly_coeffs(d, n)
    N = sum(n)                      # degree bound
    K = N + 1
    ws = [cis(2π * j / K) for j in 0:(K - 1)]
    vals = [det(I - d.M1 * Diagonal(w .^ n)) for w in ws]
    # c_m = (1/K) Σ_j vals_j w_j^{-m}
    return [sum(vals[j + 1] * cis(-2π * j * m / K) for j in 0:(K - 1)) / K for m in 0:N]
end

function polyroots(c)
    c = copy(c)
    while abs(c[end]) < 1e-12 * maximum(abs, c)
        pop!(c)
    end
    N = length(c) - 1
    C = zeros(ComplexF64, N, N)
    C[1, :] = -c[(end - 1):-1:1] ./ c[end]
    for i in 2:N
        C[i, i - 1] = 1
    end
    return eigvals(C)
end

function newton_pole(d, z; iters = 30, tol = 1e-13)
    for _ in 1:iters
        A = charmat(d, z)
        # d/dz log det A = tr(A^-1 A')
        step = 1 / tr(A \ dcharmat(d, z))
        z -= step
        abs(step) < tol * max(1, abs(z)) && break
    end
    return z
end

"""
    find_poles(d; T0, ωmax) → Vector{ComplexF64}

All poles with |Im p| ≤ ωmax, sorted by |Im p| then Im p.
"""
function find_poles(d; T0, ωmax)
    n = commensurate(d.τ; T0)
    ws = polyroots(poly_coeffs(d, n))
    P = ComplexF64[]
    kmax = ceil(Int, ωmax * T0 / 2π) + 1
    for w in ws, k in (-kmax):kmax
        z = -log(w) / T0 + 2π * im * k / T0
        abs(imag(z)) <= ωmax + 1 || continue
        z = newton_pole(d, z)
        abs(imag(z)) <= ωmax || continue
        any(q -> abs(q - z) < 1e-7, P) || push!(P, z)
    end
    return sort(P; by = p -> (round(abs(imag(p)); digits = 6), imag(p)))
end

"""
    winding_count(f, σl, σr, ω; n) → Int

Number of zeros of the analytic function f inside the rectangle [σl, σr] × [-ω, ω]
(argument principle, by unwrapping arg f along the boundary). Independent check of
`find_poles`.
"""
function winding_count(f, σl, σr, ω; n = 20000)
    path = vcat(
        [complex(σl + (σr - σl) * t, -ω) for t in range(0, 1; length = n)],
        [complex(σr, -ω + 2ω * t) for t in range(0, 1; length = 4n)],
        [complex(σr - (σr - σl) * t, ω) for t in range(0, 1; length = n)],
        [complex(σl, ω - 2ω * t) for t in range(0, 1; length = 4n)],
    )
    total = 0.0
    prev = f(path[1])
    for z in path[2:end]
        cur = f(z)
        total += angle(cur / prev)
        prev = cur
    end
    return round(Int, total / 2π)
end

# ---------------------------------------------------------------------------
# Potapov factors (paper Section 6.2, Eqs. 22–25)
#
# The approximant is kept as a list of stages in signal order (the first stage acts
# first on the input): `(:mode, p, v)` for one Potapov factor, `(:unitary, U)`.
# ---------------------------------------------------------------------------

potapov_factor(p, v, z) = I + 2real(p) * (v * v') / (z - p)
potapov_inverse(p, v, z) = I - v * v' + v * v' * (z - p) / (z + conj(p))

stage_tf(st, z) = st[1] === :mode ? potapov_factor(st[2], st[3], z) : st[2]

"T(z) of a stage list: the last stage multiplies on the left."
function stages_tf(stages, z)
    T = stage_tf(first(stages), z)
    for st in stages[2:end]
        T = stage_tf(st, z) * T
    end
    return T
end

"""
    potapov_stages(d, poles; side = :input, z0 = 0) → stages

One rank-one Potapov factor per pole, extracted one at a time.

`side = :input` is the paper's Eq. 22, T = T̃ B: factors are peeled off the input side,

    T(z) ≈ U · B_M(z) ⋯ B_1(z),

and v_k spans the row space of the (rank-one) residue of T(z) [B_{k-1}⋯B_1]^-1 at p_k.
`side = :output` peels them off the output side, T ≈ B_1 ⋯ B_M · U, with v_k spanning
the column space of the residue of [B_1⋯B_{k-1}]^-1 T(z).

The residue of T at p is M3 x y' M2 / (y' A'(p) x), with x, y the right and left null
vectors of A(p) = E(-p) - M1, so its row space is y'M2 and its column space M3 x.

The paper says to take v as the eigenvector of the residue with nonzero eigenvalue
(Section 6.2, after Eq. 24). For the input side that vector is T̃(p)v, not v; the
row space is used here.

`eigvec = true` (input side only) uses the paper's eigenvector instead, for comparison.

U makes the product exact at z0 (paper: z0 = 0).
"""
function potapov_stages(d, poles; side = :input, z0 = 0.0, eigvec = false)
    modes = Any[]
    for p in poles
        F = svd(charmat(d, p))
        F.S[end] < 1e-8 * F.S[1] || @warn "pole $p: smallest singular value $(F.S[end])"
        x, y = F.V[:, end], F.U[:, end]          # A(p) x = 0, y' A(p) = 0
        if side === :input && eigvec
            v = d.M3 * x                         # the paper's recipe: eigenvector of the residue
        elseif side === :input
            r = y' * d.M2                        # 1×N row space
            for (_, q, u) in modes
                r = r * potapov_inverse(q, u, p)
            end
            v = vec(r')
        else
            v = d.M3 * x                         # column space
            for (_, q, u) in modes
                v = potapov_inverse(q, u, p) * v
            end
        end
        push!(modes, (:mode, p, v / norm(v)))
    end
    if side === :input
        stages = Any[modes...]                   # B_1 first
        U = Tdelay(d, z0) / stages_tf(stages, z0)
        return Any[stages; (:unitary, U)]
    else
        stages = Any[reverse(modes)...]          # B_M first, B_1 last
        U = stages_tf(stages, z0) \ Tdelay(d, z0)
        return Any[(:unitary, U); stages]
    end
end

nmodes(stages) = count(st -> st[1] === :mode, stages)

# The same rational function as a plain ABCD state space in the annihilation basis,
# cascading the paper's Eq. 42 realization of each factor (A = p, B = -√κ v',
# C = √κ v, D = I). Independent of SLHQS; used to check it.
function stages_abcd(stages)
    N = size(stage_tf(first(stages), 0.0), 1)
    A = zeros(ComplexF64, 0, 0); B = zeros(ComplexF64, 0, N)
    C = zeros(ComplexF64, N, 0); D = Matrix{ComplexF64}(I, N, N)
    for st in stages
        if st[1] === :unitary
            C, D = st[2] * C, st[2] * D
        else
            p, v = st[2], st[3]
            κ = -2real(p)
            Bk, Ck = -sqrt(κ) * v', sqrt(κ) * v
            m = size(A, 1)
            A = [A zeros(m, 1); Bk*C p]          # input of the new mode is the chain's output
            B = [B; Bk * D]
            C = [C Ck]                            # D_k = I
        end
    end
    return A, B, C, D
end
