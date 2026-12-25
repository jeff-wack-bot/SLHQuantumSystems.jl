# Du, Monsel, Wieczorek & Splettstoesser, PRA 111, 013506 (2025):
# coherent feedback cooling of a Fano-mirror optomechanical cavity.
#
# Run: julia --project=examples/papers examples/papers/du_2025/model.jl   (≈ 10 min; prints the SLH systems, the checks and
# writes figures/*.png)

const HERE = @__DIR__
include(joinpath(HERE, "papermodel.jl"))
include(joinpath(HERE, "slhmodels.jl"))
using CairoMakie, Printf

const T0 = time()
stamp(msg) = (@printf("[%6.1f s] %s\n", time() - T0, msg); flush(stdout))
timed(f, msg) = (t = time(); r = f(); @printf("[%6.1f s] %s: %.2f s\n", time() - T0, msg, time() - t); flush(stdout); r)
section(s) = (println("\n", "="^100, "\n", s, "\n", "="^100); flush(stdout))

"""The named parameters of a state space, in the order given (subspace parameters such as
`fano_a_L` that appear in no matrix are skipped by naming only what is needed)."""
function psyms(q, names)
    d = Dict(string(p) => p for p in allvars(q))
    return [d[n] for n in names]
end

# ======================================================================================
section("Parameters (paper, in units of Ωm)")
# ======================================================================================

# Fig. 3 (double-sided, Ref. [53]): κ1/2π = 0.25 MHz, Ωm/2π = 0.13 MHz, γm/2π = 0.12 Hz,
# g0/2π = 50 Hz, |εp,eff|/2π = 80 MHz, n̄m = 9.6e4
const DS = (Ωm = 0.13e6, κ1 = 0.25e6 / 0.13e6, γm = 0.12 / 0.13e6, g0 = 50 / 0.13e6,
            εp = 80e6 / 0.13e6, nm = 9.6e4)
# Fig. 5 (single-sided, Ref. [47]): Ωm/2π = 1.3 MHz, κ1/2π = 20 THz, κ2/2π = 0.6 GHz,
# κf/2π = 1.08 GHz, γm/2π = 5e-3 Hz, λ/2π = 7 GHz, Δa/Ωm = 30, ga0/Ωm = 6.5e-5,
# gf0/Ωm = -1.6e-4, φ = π, ηex = 0.9, n̄m = 1e5, εp/2π = 80 GHz
const SS = (Ωm = 1.3e6, κ1 = 20e12 / 1.3e6, κ2 = 0.6e9 / 1.3e6, κf = 1.08e9 / 1.3e6,
            γm = 5e-3 / 1.3e6, λ = 7e9 / 1.3e6, Δa = 30.0, ga0 = 6.5e-5, gf0 = -1.6e-4,
            φ = 1.0π, ηex = 0.9, nm = 1e5, εp = 80e9 / 1.3e6)
println("double-sided: ", DS)
println("single-sided: ", SS)
@printf("single-sided: κ1/Ωm = %.3g (the 'seven orders of magnitude'), λ/Ωm = %.1f\n", SS.κ1, SS.λ)

# ======================================================================================
section("1. Double-sided loop (Fig. 2): SLH network")
# ======================================================================================

ds = timed(double_sided, "double_sided(): concatenate + 3 feedbackreduce (symbolic η, φ)")
println("ports in : ", ds.inputs, "\nports out: ", ds.outputs)
println("H = ", ds.H)
println("L = "); foreach(l -> println("    ", l), ds.L)
println("S = "); display(ds.S)
qds = timed(() -> QuantumStateSpace(ds), "QuantumStateSpace(ds)")
println("states: ", state_names(qds), "\ninputs: ", input_names(qds))
println("A (drift) ="); display(qds.A)
println("B[:, cav_L] (input at the Fano-side mirror) ="); display(qds.B[:, 1:2])

dsnames = ["cav_Δa", "cav_κ1", "cav_κ2", "cav_Ωm", "cav_γm", "cav_ga", "bs_η", "ph_φ"]
fA_ds, fB_ds = timed(() -> compile_AB(qds, psyms(qds, dsnames)), "build_function A, B (double-sided)")
in_ds, st_ds = input_names(qds), state_names(qds)

"""n_fin of the double-sided SLH model: ā from the DC response of the optical block, ga = g0|ā|."""
function ds_slh(; κ1, κ2, Δa, η, φ, g0 = DS.g0, εp = DS.εp, γm = DS.γm, nm = DS.nm)
    p = [Δa, κ1, κ2, 1.0, γm, 0.0, η, φ]
    A0 = fA_ds(p)
    z = -A0[1:2, 1:2] \ [sqrt(2) * εp, 0.0]            # force εp on ȧ ↔ √2 εp on ẋ_a
    p[6] = g0 * abs(complex(z...) / sqrt(2))
    return nfin_ss(fA_ds(p), fB_ds(p), in_ds, st_ds, "cav_th", nm; mech = :cav_m)
end

# ======================================================================================
section("2. Single-sided loop (Fig. 4): SLH networks")
# ======================================================================================

gi = timed(single_sided_giant, "single_sided_giant(): Fano system with split port A/B + loop")
println("H (giant-atom form) = ", gi.H)
println("L = "); foreach(l -> println("    ", l), gi.L)
qgi = timed(() -> QuantumStateSpace(gi), "QuantumStateSpace(giant)")
println("states: ", state_names(qgi), "\ninputs: ", input_names(qgi))
ginames = ["fano_Δa", "fano_Δf", "fano_λ", "fano_κ1", "fano_κ2", "fano_κf", "fano_Ωm", "fano_γm",
           "fano_gar", "fano_gai", "fano_gfr", "fano_gfi", "fano_r", "fano_t", "loss_e", "loss_ẽ",
           "ph_c", "ph_s"]
fA_gi, fB_gi = timed(() -> compile_AB(qgi, psyms(qgi, ginames)), "build_function A, B (giant)")
in_gi, st_gi = input_names(qgi), state_names(qgi)

optics = timed(single_sided_optics, "single_sided_optics(): CBS + 2 circulators + loss BS + phase (SLH)")
println("loop optics ports: ", optics.inputs, " → ", optics.outputs)
println("S[cbs_P1 ← cbs_P1] (mirror → loop → mirror) = ", optics.S[1, 1])

# the physical loop with the Breadboard optics at one point, to print it
let (bb, Sbb, bbslh) = breadboard_optics(0.7, SS.ηex, SS.φ)
    println("Breadboard loop optics: u = ", bb.u, "; S(ω=0) =")
    display(round.(Sbb, digits = 4))
    ex = timed(() -> single_sided_exact(bbslh; mirrorport = "bb_MIR"),
               "single_sided_exact(Breadboard optics at r = 0.7): concatenate + 2 feedbackreduce")
    println("H (exact loop, r = 0.7, φ = π, ηex = 0.9) = ", ex.H)
    println("L = "); foreach(l -> println("    ", l), ex.L)
end

"""
The ingredients of a single-sided model: a function from the 12 system parameters
(Δa Δf λ κ1 κ2 κf Ωm γm gar gai gfr gfi) to numeric (A, B), with input and state names.
"""
struct SSModel
    AB::Function
    inn::Vector{String}
    st::Vector{Symbol}
end

function giant_model(r, ηex, φ)
    loop = [r, sqrt(1 - r^2), sqrt(ηex), sqrt(1 - ηex), cos(φ), sin(φ)]
    return SSModel(p -> (fA_gi([p; loop]), fB_gi([p; loop])), in_gi, st_gi)
end

const exnames = ginames[1:12]
"""Physical loop: Breadboard optics (numeric, at r, ηex, φ) closed on the Fano port by feedbackreduce."""
function exact_model(r, ηex, φ; compile = true)
    _, _, bbslh = breadboard_optics(r, ηex, φ)
    q = QuantumStateSpace(single_sided_exact(bbslh; mirrorport = "bb_MIR"))
    ps = psyms(q, exnames)
    if compile
        fA, fB = compile_AB(q, ps)
        return SSModel(p -> (fA(p), fB(p)), input_names(q), state_names(q))
    end
    AB(p) = (sq = substitute(q, Dict(zip(ps, p))); (tofloat(sq.A), tofloat(sq.B)))
    return SSModel(AB, input_names(q), state_names(q))
end

"""Steady-state amplitudes ā, f̄ for a pump εp through the right mirror (port fano_R)."""
function ss_means_slh(m::SSModel, p, εp, κ2)
    A, B = m.AB(p)
    iR = findall(n -> startswith(n, "fano_R"), m.inn)
    β = εp / sqrt(2κ2)                                   # ȧ ∋ √(2κ2) β = εp
    z = -A[1:4, 1:4] \ (B[1:4, iR] * [sqrt(2) * β, 0.0])
    return complex(z[1], z[2]) / sqrt(2), complex(z[3], z[4]) / sqrt(2)
end

"""n_fin (and variances) of a single-sided SLH model at the paper's parameters."""
function ss_slh(m::SSModel; Δf, λ = SS.λ, κ1 = SS.κ1, κ2 = SS.κ2, κf = SS.κf, Δa = SS.Δa,
                εp = SS.εp, γm = SS.γm, nm = SS.nm, ga0 = SS.ga0, gf0 = SS.gf0, out = :nfin)
    p = [Δa, Δf, λ, κ1, κ2, κf, 1.0, γm, 0.0, 0.0, 0.0, 0.0]
    ā, f̄ = ss_means_slh(m, p, εp, κ2)
    ga, gf = ga0 * ā, gf0 * f̄
    p[9:12] .= (real(ga), imag(ga), real(gf), imag(gf))
    A, B = m.AB(p)
    out === :modes && return optical_modes(A)
    return nfin_ss(A, B, m.inn, m.st, "fano_th", nm; mech = :fano_m)
end

"""Complex normal-mode energies ω̃ = ω - iκ of the passive optical block (ȧ = -iω̃ a)."""
function optical_modes(A)
    n = 2
    M = [complex(A[2j - 1, 2k - 1], A[2j, 2k - 1]) for j in 1:n, k in 1:n]   # ȧ = M a
    return sort(im .* eigvals(M); by = z -> -imag(z))                        # ω̃ = iλ; [narrow (−), broad (+)]
end

ss_kw(; δ = -50.0, r = 0.7, ηex = SS.ηex, φ = SS.φ, λ = SS.λ, εp = SS.εp) =
    (; κ1 = SS.κ1, κ2 = SS.κ2, κf = SS.κf, Δa = SS.Δa, Δf = SS.Δa - δ, λ, r, ηex, φ,
     ga0 = SS.ga0, gf0 = SS.gf0, εp, γm = SS.γm, nm = SS.nm)

# ======================================================================================
section("3. Verification")
# ======================================================================================

# (a) double-sided effective parameters vs Eq. (6)
let p = [0.37, 1.3, 0.8, 1.0, 1e-3, 0.0, 0.6, 0.9]
    A = fA_ds(p)
    κe, Δe = ds_eff(; κ1 = 1.3, κ2 = 0.8, Δa = 0.37, η = 0.6, φ = 0.9)
    @printf("(a) double-sided: κtot,eff SLH %.12f  Eq.(6) %.12f ; Δeff SLH %.12f  Eq.(6) %.12f\n",
            -A[1, 1], κe, A[1, 2], Δe)
    B = fB_ds(p); D = B * B' / 2
    @printf("    diffusion B Bᵀ/2 (cavity x) %.12f vs (B2) κtot,eff %.12f\n", D[1, 1], κe)
end

# (b) single-sided giant-atom SLH drift vs paper (B5); diffusion vs (B8)
let kw = ss_kw(), (M, N, aux) = ss_paper_MN(; kw...)
    p = [kw.Δa, kw.Δf, kw.λ, kw.κ1, kw.κ2, kw.κf, 1.0, kw.γm, real(aux.ga), imag(aux.ga), real(aux.gf), imag(aux.gf)]
    A, B = giant_model(kw.r, kw.ηex, kw.φ).AB(p)
    relopt = norm(A[1:4, 1:4] - M[1:4, 1:4]) / norm(M[1:4, 1:4])
    relom = norm(A[1:4, 5:6] - M[1:4, 5:6]) + norm(A[5:6, 1:4] - M[5:6, 1:4])
    @printf("(b) giant-atom SLH drift vs paper M′ (B5): optical block rel. diff %.2e, optomech. blocks abs. diff %.2e\n", relopt, relom)
    nin = [startswith(n, "fano_th") ? kw.nm + 0.5 : 0.5 for n in in_gi]
    Dslh = B * Diagonal(nin) * B'
    @printf("    diffusion (a_x,a_x): SLH %.6e, paper N′ %.6e, ratio %.4f = |1-√η e^{iφ}|²/(1-2√η cosφ) (κ2 incl.)\n",
            Dslh[1, 1], N[1, 1], N[1, 1] / Dslh[1, 1])
    # the paper's diffusion heats the optical modes even with vacuum inputs and no mechanics
    Mo, No = M[1:4, 1:4], N[1:4, 1:4]
    Vo = lyap(Continuous, Mo, No)
    @printf("    optical occupation with vacuum inputs, no mechanics: paper N′ → n_a = %.4f, n_f = %.4f (physical: 0)\n",
            (Vo[1, 1] + Vo[2, 2] - 1) / 2, (Vo[3, 3] + Vo[4, 4] - 1) / 2)
    Vs = lyap(Continuous, A[1:4, 1:4], Dslh[1:4, 1:4])
    @printf("                                                    SLH        → n_a = %.1e, n_f = %.1e\n",
            (Vs[1, 1] + Vs[2, 2] - 1) / 2, (Vs[3, 3] + Vs[4, 4] - 1) / 2)
end

# (c) mean field: SLH DC response vs Eq. (13)
let kw = ss_kw(), e = ss_eff(; κ1 = kw.κ1, κ2 = kw.κ2, κf = kw.κf, Δa = kw.Δa, Δf = kw.Δf, λ = kw.λ,
                              g = sqrt(kw.r^2 * (1 - kw.r^2) * kw.ηex) * cis(kw.φ))
    ā, f̄ = ss_means(e, kw.εp)
    p = [kw.Δa, kw.Δf, kw.λ, kw.κ1, kw.κ2, kw.κf, 1.0, kw.γm, 0, 0, 0, 0]
    ās, f̄s = ss_means_slh(giant_model(kw.r, kw.ηex, kw.φ), p, kw.εp, kw.κ2)
    @printf("(c) mean field (δ=-50, r=0.7): ā Eq.(13) %s, SLH %s (rel %.1e); f̄ rel %.1e\n",
            string(round(ā, sigdigits = 6)), string(round(ās, sigdigits = 6)), abs(ās - ā) / abs(ā), abs(f̄s - f̄) / abs(f̄))
end

# (d) exact loop: feedbackreduce vs the closed form (paper's formulas with g → g/(1+g))
let r = 0.6, ηex = 0.9, φ = 0.7π, kw = ss_kw(r = 0.6, φ = 0.7π)
    g = r * sqrt(1 - r^2) * sqrt(ηex) * cis(φ); gt = g / (1 + g)
    m = exact_model(r, ηex, φ; compile = false)
    p = [kw.Δa, kw.Δf, kw.λ, kw.κ1, kw.κ2, kw.κf, 1.0, kw.γm, 0, 0, 0, 0]
    A, B = m.AB(p)
    e = ss_eff(; κ1 = kw.κ1, κ2 = kw.κ2, κf = kw.κf, Δa = kw.Δa, Δf = kw.Δf, λ = kw.λ, g = gt)
    @printf("(d) exact loop (r=0.6, φ=0.7π): κa,eff SLH %.10e closed form %.10e\n", -A[1, 1], e.κa)
    @printf("    Δa,eff SLH %.10e closed form %.10e;  Re G SLH %.10e closed form %.10e\n", A[1, 2], e.Δae, A[1, 4], real(e.G))
    @printf("    loop gain g = %s, g/(1+g) = %s; paper's κa,eff (first order in g) = %.6e\n",
            string(round(g, digits = 5)), string(round(gt, digits = 5)), ss_eff(; κ1 = kw.κ1, κ2 = kw.κ2, κf = kw.κf, Δa = kw.Δa, Δf = kw.Δf, λ = kw.λ, g).κa)
end

let r = 0.6, ηex = 0.9, φ = 0.7π
    # SLH-built loop optics vs Breadboard loop optics: compare the columns seen from the mirror
    vars = Dict(string(v) => v for v in parameters(optics))
    sub = Dict(vars["cbs_r"] => r, vars["cbs_t"] => sqrt(1 - r^2), vars["loss_e"] => sqrt(ηex),
               vars["loss_ẽ"] => sqrt(1 - ηex), vars["ph_c"] => cos(φ), vars["ph_s"] => sin(φ))
    num(x) = ComplexF64(Symbolics.value(substitute(Num(x), sub)))
    Sslh = [num(real(z)) + im * num(imag(z)) for z in optics.S]
    _, Sbb, _ = breadboard_optics(r, ηex, φ)
    # mirror column: where the light leaving the mirror goes (port orders differ; compare as sorted magnitudes and the P1→P1 element)
    @printf("(e) loop optics: S[mirror←mirror] SLH %s, Breadboard %s; sorted |column| agree to %.1e; unitarity SLH %.1e, Breadboard %.1e\n",
            string(round(Sslh[1, 1], digits = 6)), string(round(Sbb[1, 1], digits = 6)),
            norm(sort(abs.(Sslh[:, 1])) - sort(abs.(Sbb[:, 1]))), norm(Sslh' * Sslh - I), norm(Sbb' * Sbb - I))
    # delay: Breadboard with a 1 m loop at ω = Ωm vs the zero-delay (Markov) S used in SLH
    _, S1m, _ = breadboard_optics(r, ηex, φ; L = 1.0, ω = SS.Ωm * 2π)
    @printf("    1 m loop at ω = Ωm: |S(ω)[1,1] - S(0)[1,1]| = %.2e (delay 3.3 ns; Markov limit holds at Ωm)\n", abs(S1m[1, 1] - Sbb[1, 1]))
end

# (f) n_fin: SLH (Lindblad mechanics, consistent noise) vs paper equations with consistent noise
let kw = ss_kw()
    np = ss_paper(; kw...)[1]
    nc = nfin_from(ss_paper_MN(; kw..., noise = :consistent)[1:2]...)[1]
    ns = ss_slh(giant_model(kw.r, kw.ηex, kw.φ); Δf = kw.Δf)[1]
    @printf("(f) n_fin at δ=-50Ωm, r=0.7: paper eqs %.5f; paper drift + consistent noise %.5f; SLH giant-atom %.5f (rel. diff to previous %.1e)\n",
            np, nc, ns, abs(ns - nc) / nc)
    nd = ds_paper(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = 1.0, η = 0.92, φ = 0.0, g0 = DS.g0, εp = DS.εp, γm = DS.γm, nm = DS.nm)[1]
    nds = ds_slh(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = 1.0, η = 0.92, φ = 0.0)[1]
    @printf("    double-sided Δa=Ωm, φ=0, η=0.92: paper eqs %.5f, SLH %.5f (rel %.1e; Brownian vs Lindblad mechanical damping)\n",
            nd, nds, abs(nds - nd) / nd)
end

# (g) numerical conditioning: Float64 lyap vs BigFloat Kronecker solve (κ1/γm ~ 4e15)
let kw = ss_kw(), (M, N, _) = ss_paper_MN(; kw...)
    V = lyap(Continuous, M, N)
    Mb = big.(M); Nb = big.(N); n = size(M, 1)
    K = kron(Matrix{BigFloat}(I, n, n), Mb) + kron(Mb, Matrix{BigFloat}(I, n, n))
    Vb = reshape(K \ (-vec(Nb)), n, n)
    @printf("(g) Lyapunov Float64 vs BigFloat: n_fin %.12f vs %.12f (rel %.1e)\n",
            (V[5, 5] + V[6, 6] - 1) / 2, Float64((Vb[5, 5] + Vb[6, 6] - 1) / 2),
            abs((V[5, 5] + V[6, 6] - 1) / 2 - Float64((Vb[5, 5] + Vb[6, 6] - 1) / 2)) / Float64((Vb[5, 5] + Vb[6, 6] - 1) / 2))
end

# (h) normal modes: Eq. (12) vs eigenvalues of the SLH optical drift
let kw = ss_kw(), e = ss_eff(; κ1 = kw.κ1, κ2 = kw.κ2, κf = kw.κf, Δa = kw.Δa, Δf = kw.Δf, λ = kw.λ,
                              g = sqrt(kw.r^2 * (1 - kw.r^2) * kw.ηex) * cis(kw.φ))
    wp, wm = ss_normalmodes(e)
    w = ss_slh(giant_model(kw.r, kw.ηex, kw.φ); Δf = kw.Δf, out = :modes)
    @printf("(h) normal modes (δ=-50, r=0.7): Eq.(12) ω̃- = %s, SLH %s; ω̃+ = %s, SLH %s\n",
            string(round(wm, sigdigits = 8)), string(round(w[1], sigdigits = 8)), string(round(wp, sigdigits = 6)), string(round(w[2], sigdigits = 6)))
end

# ======================================================================================
section("4. Sweep cost: substitute vs compiled")
# ======================================================================================
let kw = ss_kw(), ps = psyms(qgi, ginames)
    v = [kw.Δa, kw.Δf, kw.λ, kw.κ1, kw.κ2, kw.κf, 1.0, kw.γm, 1e-4, 1e-4, 1e-2, 1e-2, 0.7, sqrt(1 - 0.49), sqrt(0.9), sqrt(0.1), -1.0, 0.0]
    d = Dict(zip(ps, v))
    substitute(qgi, d)
    t1 = @elapsed for _ in 1:5; substitute(qgi, d); end
    fA_gi(v); fB_gi(v)
    t2 = @elapsed for _ in 1:1000; fA_gi(v); fB_gi(v); end
    M = fA_gi(v); N = fB_gi(v) * fB_gi(v)'
    t3 = @elapsed for _ in 1:1000; lyap(Continuous, M, N); end
    @printf("per point: substitute(qss, dict) %.3f s; compiled A,B %.1f µs; lyap 6×6 %.1f µs\n", t1 / 5, t2 * 1e3, t3 * 1e3)
end

# ======================================================================================
section("5. Figures")
# ======================================================================================
mkpath(joinpath(HERE, "figures"))
savefig(name, fig) = (save(joinpath(HERE, "figures", name), fig); stamp("wrote figures/$name"))

lg(x) = isnan(x) ? NaN : log10(x)
function nmap!(ax, xs, ys, Z; crange = (-1, 4))
    hm = heatmap!(ax, xs, ys, lg.(Z); colormap = :viridis, colorrange = crange, nan_color = :white)
    Zc = replace(Z, NaN => 1e9)
    contour!(ax, xs, ys, Zc; levels = [1.0], color = :red, linewidth = 1.5)
    return hm
end
grid(f, xs, ys) = [f(x, y) for x in xs, y in ys]

# ---------------------------------------------------------------- Fig. 3
stamp("Fig. 3")
φs = range(-1, 1, 161); Δs = range(-4, 6, 161)
Z3a = timed(() -> grid((φ, Δ) -> ds_slh(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = Δ, η = 0.95, φ = φ * π)[1], φs, Δs), "Fig 3a SLH map 161²")
Z3ap = grid((φ, Δ) -> ds_paper(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = Δ, η = 0.95, φ = φ * π, g0 = DS.g0, εp = DS.εp, γm = DS.γm, nm = DS.nm)[1], φs, Δs)
ok = .!isnan.(Z3a) .& .!isnan.(Z3ap)
@printf("Fig 3a: SLH vs paper eqs: max rel diff %.2e over %d stable points; unstable-set mismatch %d points\n",
        maximum(abs.(Z3a[ok] .- Z3ap[ok]) ./ Z3ap[ok]), count(ok), count(isnan.(Z3a) .!= isnan.(Z3ap)))
ηs = range(0, 0.999, 400)
n3b0 = [ds_slh(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = 1.0, η, φ = 0.0)[1] for η in ηs]
n3b1 = [ds_slh(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = 1.0, η, φ = -0.1π)[1] for η in ηs]
n3bp = [ds_paper(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = 1.0, η, φ = 0.0, g0 = DS.g0, εp = DS.εp, γm = DS.γm, nm = DS.nm)[1] for η in ηs]
let i = argmin(replace(n3b0, NaN => Inf)), j = argmin(replace(n3bp, NaN => Inf))
    @printf("Fig 3b (φ=0): min n_fin SLH %.3f at η = %.3f; paper eqs %.3f at η = %.3f (paper text: ≈0.59 at η≈0.92)\n",
            n3b0[i], ηs[i], n3bp[j], ηs[j])
    k = findfirst(isnan, n3b0); @printf("        unstable from η = %.3f\n", ηs[something(k, length(ηs))])
end
ks = 10 .^ range(-2, 2, 161); ηc = range(0, 0.999, 161)
Z3c = timed(() -> grid((k, η) -> ds_slh(; κ1 = DS.κ1, κ2 = k * DS.κ1, Δa = 1.0, η, φ = 0.0)[1], ks, ηc), "Fig 3c SLH map 161²")
n3d8 = [ds_slh(; κ1 = DS.κ1, κ2 = k * DS.κ1, Δa = 1.0, η = 0.8, φ = 0.0)[1] for k in ks]
n3d9 = [ds_slh(; κ1 = DS.κ1, κ2 = k * DS.κ1, Δa = 1.0, η = 0.9, φ = 0.0)[1] for k in ks]
@printf("Fig 3d: min n_fin η=0.8 at κ2/κ1 = %.2f (%.3f); η=0.9 at κ2/κ1 = %.2f (%.3f)\n",
        ks[argmin(n3d8)], minimum(n3d8), ks[argmin(n3d9)], minimum(n3d9))
let fig = Figure(size = (1000, 800))
    ax = Axis(fig[1, 1]; xlabel = "φ/π", ylabel = "Δa/Ωm", title = "Fig. 3(a): log10 n_fin, η = 0.95, κ2 = κ1")
    hm = nmap!(ax, φs, Δs, Z3a)
    lines!(ax, φs, 1 .+ 2DS.κ1 * sqrt(0.95) .* sin.(π .* φs); color = :white, linestyle = :dash)
    scatter!(ax, [0.0, -0.1], [1.0, 1.0]; marker = [:rect, :circle], color = [:orange, :green], markersize = 12)
    ylims!(ax, extrema(Δs)...)
    Colorbar(fig[1, 2], hm)
    ax = Axis(fig[1, 3]; xlabel = "η", ylabel = "n_fin", yscale = log10, title = "Fig. 3(b): Δa = Ωm")
    band!(ax, [0, 1], [1e-1, 1e-1], [1, 1]; color = (:cyan, 0.3))
    lines!(ax, ηs, n3b0; color = :orange, label = "φ = 0 (SLH)")
    lines!(ax, ηs, n3bp; color = :black, linestyle = :dash, label = "φ = 0 (paper eqs)")
    lines!(ax, ηs, n3b1; color = :green, linestyle = :dot, label = "φ = -0.1π (SLH; green φ assumed)")
    ylims!(ax, 0.3, 1e4); axislegend(ax; position = :lb)
    ax = Axis(fig[2, 1]; xlabel = "κ2/κ1", ylabel = "η", xscale = log10, title = "Fig. 3(c): Δa = Ωm, φ = 0")
    hm = nmap!(ax, ks, ηc, Z3c)
    hlines!(ax, [0.8]; color = :black, linestyle = :dash); hlines!(ax, [0.9]; color = :red, linestyle = :dot)
    Colorbar(fig[2, 2], hm)
    ax = Axis(fig[2, 3]; xlabel = "κ2/κ1", ylabel = "n_fin", xscale = log10, yscale = log10, title = "Fig. 3(d)")
    lines!(ax, ks, n3d8; color = :black, linestyle = :dash, label = "η = 0.8")
    lines!(ax, ks, n3d9; color = :red, linestyle = :dot, label = "η = 0.9")
    hlines!(ax, [1.0]; color = :cyan)
    axislegend(ax; position = :ct)
    savefig("fig3_double_sided.png", fig)
end

# ---------------------------------------------------------------- Fig. 5
stamp("Fig. 5")
rs = range(0.01, 0.99, 99); δs = range(-58, -48, 101)
gmodels = Dict{Tuple{Float64, Float64, Float64}, SSModel}()
gm(r, ηex = SS.ηex, φ = SS.φ) = get!(() -> giant_model(r, ηex, φ), gmodels, (r, ηex, φ))
Z5a_p = timed(() -> grid((r, δ) -> ss_paper(; ss_kw(; δ, r)...)[1], rs, δs), "Fig 5a paper-eq map 99×101")
Z5a_s = timed(() -> grid((r, δ) -> ss_slh(gm(r); Δf = SS.Δa - δ)[1], rs, δs), "Fig 5a SLH (giant-atom) map 99×101")
let i = argmin(replace(Z5a_p, NaN => Inf)), j = argmin(replace(Z5a_s, NaN => Inf))
    @printf("Fig 5a: min n_fin paper eqs %.3f at r=%.2f, δ=%.0f; SLH giant %.3f at r=%.2f, δ=%.0f; area n<1: paper %d, SLH %d points\n",
            Z5a_p[i], rs[i[1]], δs[i[2]], Z5a_s[j], rs[j[1]], δs[j[2]], count(<(1), filter(!isnan, Z5a_p)), count(<(1), filter(!isnan, Z5a_s)))
end
r5 = range(0.0, 0.99, 100)
v5p = [ss_paper(; ss_kw(; r)...) for r in r5]
v5s = [ss_slh(gm(r); Δf = SS.Δa + 50)[1] for r in r5]
rx = range(0.0, 0.95, 20)
exmodels = Dict{Tuple{Float64, Float64}, SSModel}()
xm(r, φ) = get!(() -> exact_model(r, SS.ηex, φ; compile = false), exmodels, (r, φ))
v5x = timed(() -> [ss_slh(xm(r, SS.φ); Δf = SS.Δa + 50)[1] for r in rx], "Fig 5b exact loop, 20 rebuilds (Breadboard optics + SLH + substitute)")
let i = argmin(first.(v5p))
    # where is ω−?  normal modes at the minimum (paper text: ω−/Ωm ≈ 1.1)
    kw = ss_kw(; r = r5[i]); e = ss_eff(; κ1 = kw.κ1, κ2 = kw.κ2, κf = kw.κf, Δa = kw.Δa, Δf = kw.Δf, λ = kw.λ,
                                        g = sqrt(kw.r^2 * (1 - kw.r^2) * kw.ηex) * cis(kw.φ))
    wm = ss_normalmodes(e)[2]
    @printf("Fig 5b (δ=-50): min n_fin paper eqs %.3f at r = %.2f (ω−/Ωm = %.2f, κ−/Ωm = %.2f); SLH giant %.3f; exact loop min %.3f at r = %.2f\n",
            v5p[i][1], r5[i], real(wm), -imag(wm), minimum(filter(!isnan, v5s)), minimum(filter(!isnan, v5x)), rx[argmin(replace(v5x, NaN => Inf))])
    @printf("        no feedback (r = 0): paper %.1f, SLH %.1f\n", v5p[1][1], v5s[1])
end
εs = range(1, 140, 140) .* (1e9 / SS.Ωm)
Z5c = timed(() -> grid((r, ε) -> ss_paper(; ss_kw(; r, εp = ε)...)[1], rs, εs), "Fig 5c paper-eq map")
Z5c_s = grid((r, ε) -> ss_slh(gm(r); Δf = SS.Δa + 50, εp = ε)[1], rs, εs)
let fig = Figure(size = (1300, 800))
    ax = Axis(fig[1, 1]; xlabel = "r_CBS", ylabel = "δ/Ωm", title = "Fig. 5(a): log10 n_fin, paper eqs (11), (B5)-(B8)")
    hm = nmap!(ax, rs, δs, Z5a_p; crange = (-1, 5)); hlines!(ax, [-50]; color = :black, linestyle = :dot)
    ax = Axis(fig[1, 2]; xlabel = "r_CBS", ylabel = "δ/Ωm", title = "Fig. 5(a): SLH giant-atom loop (paper drift, consistent noise)")
    nmap!(ax, rs, δs, Z5a_s; crange = (-1, 5)); hlines!(ax, [-50]; color = :black, linestyle = :dot)
    Colorbar(fig[1, 3], hm)
    ax = Axis(fig[2, 1]; xlabel = "r_CBS", ylabel = "", yscale = log10, title = "Fig. 5(b): δ = -50Ωm")
    band!(ax, [0, 1], [1e-1, 1e-1], [1, 1]; color = (:cyan, 0.3))
    lines!(ax, r5, first.(v5p); color = :black, label = "n_fin paper eqs")
    lines!(ax, r5, getindex.(v5p, 2); color = :blue, linestyle = :dash, label = "⟨δx²⟩ paper eqs")
    lines!(ax, r5, getindex.(v5p, 3); color = :red, linestyle = :dot, label = "⟨δp²⟩ paper eqs")
    lines!(ax, r5, v5s; color = :orange, label = "n_fin SLH giant-atom")
    scatterlines!(ax, rx, v5x; color = :purple, label = "n_fin SLH physical loop")
    ylims!(ax, 0.1, 1e2); axislegend(ax; position = :lt)
    ax = Axis(fig[2, 2]; xlabel = "r_CBS", ylabel = "εp/2π [GHz]", title = "Fig. 5(c): paper eqs, δ = -50Ωm")
    hm = nmap!(ax, rs, εs .* (SS.Ωm / 1e9), Z5c; crange = (-1, 5)); hlines!(ax, [80]; color = :yellow, linestyle = :dash)
    savefig("fig5_single_sided.png", fig)
end

# ---------------------------------------------------------------- Fig. 6
stamp("Fig. 6")
λs = range(5250, 5450, 101)
Z6a = timed(() -> grid((r, λ) -> ss_paper(; ss_kw(; r, λ)...)[1], rs, λs), "Fig 6a paper-eq map")
Z6a_s = grid((r, λ) -> ss_slh(gm(r); Δf = SS.Δa + 50, λ)[1], rs, λs)
λ1 = range(5250, 5450, 201)
v6p = [ss_paper(; ss_kw(; λ)...) for λ in λ1]
v6s = [ss_slh(gm(0.7); Δf = SS.Δa + 50, λ)[1] for λ in λ1]
xm07 = timed(() -> exact_model(0.7, SS.ηex, SS.φ), "exact loop model at r = 0.7 (compiled)")
v6x = [ss_slh(xm07; Δf = SS.Δa + 50, λ)[1] for λ in λ1]
rng(v) = isempty(v) ? "none" : string(extrema(v))
@printf("Fig 6b (r=0.7): λ range with n_fin<1: paper eqs %s; SLH giant %s; physical loop %s (Ωm units)\n",
        rng(λ1[first.(v6p) .< 1]), rng(λ1[v6s .< 1]), rng(λ1[v6x .< 1]))
let fig = Figure(size = (1300, 450))
    ax = Axis(fig[1, 1]; xlabel = "r_CBS", ylabel = "λ/Ωm", title = "Fig. 6(a): paper eqs")
    hm = nmap!(ax, rs, λs, Z6a; crange = (-1, 5)); hlines!(ax, [SS.λ]; color = :white, linestyle = :dash)
    ax = Axis(fig[1, 2]; xlabel = "r_CBS", ylabel = "λ/Ωm", title = "Fig. 6(a): SLH giant-atom")
    nmap!(ax, rs, λs, Z6a_s; crange = (-1, 5)); hlines!(ax, [SS.λ]; color = :white, linestyle = :dash)
    Colorbar(fig[1, 3], hm)
    ax = Axis(fig[1, 4]; xlabel = "λ/Ωm", yscale = log10, title = "Fig. 6(b): r_CBS = 0.7")
    band!(ax, [5250, 5450], [1e-1, 1e-1], [1, 1]; color = (:cyan, 0.3))
    lines!(ax, λ1, first.(v6p); color = :black, label = "n_fin paper eqs")
    lines!(ax, λ1, getindex.(v6p, 2); color = :blue, linestyle = :dash, label = "⟨δx²⟩ paper")
    lines!(ax, λ1, getindex.(v6p, 3); color = :red, linestyle = :dot, label = "⟨δp²⟩ paper")
    lines!(ax, λ1, v6s; color = :orange, label = "n_fin SLH giant")
    lines!(ax, λ1, v6x; color = :purple, label = "n_fin SLH physical loop")
    ylims!(ax, 0.1, 1e3); axislegend(ax; position = :lt)
    savefig("fig6_lambda.png", fig)
end

# ---------------------------------------------------------------- Fig. 7
stamp("Fig. 7")
κm(e) = -imag(ss_normalmodes(e)[2])
function κminus_paper(r, φ)
    kw = ss_kw(; r, φ)
    return -imag(ss_normalmodes(ss_eff(; κ1 = kw.κ1, κ2 = kw.κ2, κf = kw.κf, Δa = kw.Δa, Δf = kw.Δf, λ = kw.λ,
                                       g = sqrt(r^2 * (1 - r^2) * kw.ηex) * cis(φ)))[2])
end
k7p0 = [κminus_paper(r, 0.0) for r in r5]; k7pπ = [κminus_paper(r, π) for r in r5]
k7s0 = [-imag(ss_slh(gm(r, SS.ηex, 0.0); Δf = SS.Δa + 50, out = :modes)[1]) for r in r5]
k7sπ = [-imag(ss_slh(gm(r); Δf = SS.Δa + 50, out = :modes)[1]) for r in r5]
k7x0 = timed(() -> [-imag(ss_slh(xm(r, 0.0); Δf = SS.Δa + 50, out = :modes)[1]) for r in rx], "Fig 7a exact loop φ=0, 20 rebuilds")
k7xπ = [-imag(ss_slh(xm(r, SS.φ); Δf = SS.Δa + 50, out = :modes)[1]) for r in rx]
@printf("Fig 7a: Eq.(12) vs SLH giant eigenvalues: max rel diff κ− %.1e (φ=0), %.1e (φ=π)\n",
        maximum(abs.(k7s0 .- k7p0) ./ k7p0), maximum(abs.(k7sπ .- k7pπ) ./ k7pπ))
@printf("        κ−/Ωm at r = 0.7: φ=0 %.3f, φ=π %.3f (Eq. 12); physical loop φ=π at r=%.2f: %.3f\n",
        k7p0[71], k7pπ[71], rx[end-6], k7xπ[end-6])
φ7 = range(0, 2, 121)
Z7b = timed(() -> grid((r, φ) -> ss_paper(; ss_kw(; r, φ = φ * π)...)[1], rs, φ7), "Fig 7b paper-eq map")
Z7b_s = grid((r, φ) -> ss_slh(gm(r, SS.ηex, φ * π); Δf = SS.Δa + 50)[1], rs, φ7)
ηx7 = range(0.02, 1, 99)
Z7c = timed(() -> grid((r, ηx) -> ss_paper(; ss_kw(; r, ηex = ηx)...)[1], rs, ηx7), "Fig 7c paper-eq map")
Z7c_s = grid((r, ηx) -> ss_slh(gm(r, ηx); Δf = SS.Δa + 50)[1], rs, ηx7)
@printf("Fig 7c: smallest ηex with some n_fin<1: paper eqs %.2f, SLH giant %.2f (paper text: ground state still at ηex = 0.2)\n",
        ηx7[findfirst(j -> any(<(1), filter(!isnan, Z7c[:, j])), 1:length(ηx7))],
        ηx7[findfirst(j -> any(<(1), filter(!isnan, Z7c_s[:, j])), 1:length(ηx7))])
let fig = Figure(size = (1300, 800))
    ax = Axis(fig[1, 1]; xlabel = "r_CBS", ylabel = "κ−/Ωm", yscale = log10, title = "Fig. 7(a): narrow normal-mode linewidth")
    lines!(ax, r5, k7p0; color = :blue, label = "φ = 0, Eq. (12)")
    lines!(ax, r5, k7pπ; color = :red, label = "φ = π, Eq. (12)")
    scatter!(ax, r5[1:5:end], k7s0[1:5:end]; color = :blue, marker = :x, label = "φ = 0, SLH giant eig")
    scatter!(ax, r5[1:5:end], k7sπ[1:5:end]; color = :red, marker = :x, label = "φ = π, SLH giant eig")
    scatterlines!(ax, rx, k7x0; color = :blue, linestyle = :dot, marker = :circle, label = "φ = 0, physical loop")
    scatterlines!(ax, rx, k7xπ; color = :red, linestyle = :dot, marker = :circle, label = "φ = π, physical loop")
    hlines!(ax, [1.0]; color = :gray); axislegend(ax; position = :lt)
    ax = Axis(fig[1, 2]; xlabel = "r_CBS", ylabel = "φ/π", title = "Fig. 7(b): paper eqs")
    hm = nmap!(ax, rs, φ7, Z7b; crange = (-1, 5))
    ax = Axis(fig[1, 3]; xlabel = "r_CBS", ylabel = "φ/π", title = "Fig. 7(b): SLH giant-atom")
    nmap!(ax, rs, φ7, Z7b_s; crange = (-1, 5)); Colorbar(fig[1, 4], hm)
    ax = Axis(fig[2, 2]; xlabel = "r_CBS", ylabel = "ηex", title = "Fig. 7(c): paper eqs")
    nmap!(ax, rs, ηx7, Z7c; crange = (-1, 5))
    ax = Axis(fig[2, 3]; xlabel = "r_CBS", ylabel = "ηex", title = "Fig. 7(c): SLH giant-atom")
    nmap!(ax, rs, ηx7, Z7c_s; crange = (-1, 5))
    savefig("fig7_linewidth_phase_efficiency.png", fig)
end

# ---------------------------------------------------------------- Fig. 9
stamp("Fig. 9")
v9a = [ds_slh(; κ1 = DS.κ1, κ2 = DS.κ1, Δa = 1.0, η, φ = 0.0) for η in ηs]
ε9 = range(0.01, 1.4, 140) .* (1e11 / SS.Ωm)
v9b = [ss_paper(; ss_kw(; εp = ε)...) for ε in ε9]
v9bs = [ss_slh(gm(0.7); Δf = SS.Δa + 50, εp = ε) for ε in ε9]
let fig = Figure(size = (1000, 400))
    ax = Axis(fig[1, 1]; xlabel = "η", ylabel = "log10", title = "Fig. 9(a): double-sided, φ = 0 (SLH)")
    lines!(ax, ηs, lg.(first.(v9a)); color = :black, label = "n_fin")
    lines!(ax, ηs, lg.(getindex.(v9a, 2)); color = :blue, linestyle = :dash, label = "⟨δx²⟩")
    lines!(ax, ηs, lg.(getindex.(v9a, 3)); color = :red, linestyle = :dot, label = "⟨δp²⟩")
    axislegend(ax)
    ax = Axis(fig[1, 2]; xlabel = "εp/2π [100 GHz]", ylabel = "log10", title = "Fig. 9(b): single-sided, r = 0.7")
    lines!(ax, ε9 .* (SS.Ωm / 1e11), lg.(first.(v9b)); color = :black, label = "n_fin paper eqs")
    lines!(ax, ε9 .* (SS.Ωm / 1e11), lg.(getindex.(v9b, 2)); color = :blue, linestyle = :dash, label = "⟨δx²⟩ paper")
    lines!(ax, ε9 .* (SS.Ωm / 1e11), lg.(getindex.(v9b, 3)); color = :red, linestyle = :dot, label = "⟨δp²⟩ paper")
    lines!(ax, ε9 .* (SS.Ωm / 1e11), lg.(first.(v9bs)); color = :orange, label = "n_fin SLH giant")
    vlines!(ax, [0.8]; color = :black, linestyle = :dot); axislegend(ax)
    savefig("fig9_equipartition.png", fig)
end

# ---------------------------------------------------------------- Fig. 10 (Appendix D)
stamp("Fig. 10")
fds = timed(fano_double_sided, "fano_double_sided()")
qfds = timed(() -> QuantumStateSpace(fds), "QuantumStateSpace(fano double-sided)")
fdsnames = ["fano_Δa", "fano_Δf", "fano_λ", "fano_κ1", "fano_κ2", "fano_κf", "fano_Ωm", "fano_γm",
            "fano_gar", "fano_gai", "fano_gfr", "fano_gfi", "bs_η", "ph_φ"]
fA_fds, _ = compile_AB(qfds, psyms(qfds, fdsnames))
const P10 = (κ1 = SS.κ1, κf = SS.κf, Δa = 30.0, Δf = 30.0 - 18.2, λ = 805e6 / SS.Ωm)
modes10(κ2, η, φ) = optical_modes(fA_fds([P10.Δa, P10.Δf, P10.λ, P10.κ1, κ2, P10.κf, 1.0, 0.0, 0, 0, 0, 0, η, φ]))
function modesD1(κ2, η, φ)    # Eq. (D1)
    κ12 = sqrt(P10.κ1 * κ2); κ2f = sqrt(κ2 * P10.κf)
    κte = P10.κ1 + κ2 - 2κ12 * sqrt(η) * cos(φ); Δae = P10.Δa - 2κ12 * sqrt(η) * sin(φ)
    G = P10.λ - im * sqrt(P10.κ1 * P10.κf); Gp = G + 2im * κ2f * sqrt(η) * cis(φ)
    s = sqrt(((Δae - P10.Δf) / 2 - im * (κte - P10.κf) / 2)^2 + G * Gp)
    c = (Δae + P10.Δf) / 2 - im * (κte + P10.κf) / 2
    return sort([c + s, c - s]; by = z -> -imag(z))
end
let errs = [abs(modes10(κ2, η, φ)[1] - modesD1(κ2, η, φ)[1]) / abs(modesD1(κ2, η, φ)[1])
            for κ2 in (SS.κ2, SS.κ1), η in (0.0, 0.3, 0.9), φ in (0.0, 1.0, 2.5)]
    @printf("Fig 10: SLH eigenvalues vs Eq. (D1): max rel diff of ω̃− over 18 points %.1e\n", maximum(errs))
end
η10 = range(0, 0.99, 100); φ10 = range(0, 2, 101)
let fig = Figure(size = (1100, 800))
    for (row, κ2, lbl) in ((1, SS.κ2, "κ2/2π = 0.6 GHz"), (2, SS.κ1, "κ2/2π = 20 THz"))
        W = grid((η, φ) -> modes10(κ2, η, φ * π)[1], η10, φ10)
        ax = Axis(fig[row, 1]; xlabel = "η", ylabel = "φ/π", title = "Fig. 10: ω−/Ωm, $lbl")
        hm = heatmap!(ax, η10, φ10, real.(W)); Colorbar(fig[row, 2], hm)
        ax = Axis(fig[row, 3]; xlabel = "η", ylabel = "φ/π", title = "Fig. 10: log10 κ−/Ωm, $lbl")
        hm = heatmap!(ax, η10, φ10, log10.(-imag.(W))); Colorbar(fig[row, 4], hm)
        @printf("Fig 10 (%s): ω−/Ωm range %s, κ−/Ωm range %s\n", lbl, string(round.(extrema(real.(W)), sigdigits = 4)),
                string(round.(extrema(-imag.(W)), sigdigits = 4)))
    end
    savefig("fig10_double_sided_fano_modes.png", fig)
end

# ---------------------------------------------------------------- Breadboard diagram of the loop optics
try
    render(SSFB, joinpath(HERE, "figures", "loop_optics_breadboard.png"))
    stamp("wrote figures/loop_optics_breadboard.png")
catch e
    println("Breadboard render failed: ", sprint(showerror, e))
end
stamp("done")
