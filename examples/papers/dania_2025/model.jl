# Dania et al., "High-purity quantum optomechanics at room temperature",
# Nature Physics 21, 1603 (2025).
#
# Linearized coherent-scattering model of the librational α mode of a levitated
# nanoparticle coupled to a Fabry-Perot cavity, built as an SLH system with
# SLHQuantumSystems. Run with `julia --project=examples/papers examples/papers/dania_2025/model.jl`.
#
# Frame: rotating at the tweezer frequency ω_tw. Δ = ω_c − ω_tw (the paper's
# convention, cavity above the tweezer), so cooling is at Δ = +Ω.

using SLHQuantumSystems, SecondQuantizedAlgebra, Symbolics
using LinearAlgebra, Printf
using CairoMakie
using Breadboard
using QuantumOptics
BLAS.set_num_threads(4)   # the dense master-equation check otherwise takes every core

const HERE = @__DIR__
const FIG = joinpath(HERE, "figures")
mkpath(FIG)

# ═══════════════════════════════════════════════════════════════════════════
# 1. SLH system
# ═══════════════════════════════════════════════════════════════════════════
#
# Modes: cavity fluctuation d (around the elastic coherent amplitude α) and
# libration b. Ports (all with vacuum input except `gas`):
#   cav : cavity decay through the mirrors            L = √κ d
#   pn  : tweezer laser frequency noise φ̇ (white)      L = √Sφ (α* d + α d†)  (Hermitian)
#   fs  : free-space scattering (radiation-torque      L = √μ (b + b†)/√2,  μ = 2Γ_BA
#         shot noise); the backward heterodyne detects a fraction η of it
#   gas : gas collisions, thermal input n_th            L = √γg b

subs = [OpticalMode("cav"), MechanicalMode("lib")]
a, = operators(subs, "cav")
b, = operators(subs, "lib")
@variables Δ Ωm g κ Sφ αr αi μ γg

ports = ["cav", "pn", "fs", "gas"]
H = Δ * a' * a + Ωm * b' * b + g * (a + a') * (b + b')
L = [sqrt(κ) * a,
     sqrt(Sφ) * ((αr - im * αi) * a + (αr + im * αi) * a'),
     sqrt(μ) * (b + b') / sqrt(2),
     sqrt(γg) * b]
slh = SLH("cs", subs, ports, ports, Matrix{Int}(I, 4, 4), L, H)

println("── SLH ──")
println("H = ", slh.H)
for (p, l) in zip(ports, slh.L)
    println("L[$p] = ", l)
end
println("S = I(4)")

t0 = time()
qss = QuantumStateSpace(slh)                                  # quadrature basis
t_quad = time() - t0
t0 = time()
qac = QuantumStateSpace(slh, AnnihilationCreationBasis())     # for spectra
t_ac = time() - t0
@printf("QuantumStateSpace build: quadrature %.1f s, annihilation-creation %.1f s (incl. compilation)\n", t_quad, t_ac)

println("\n── ABCD (quadrature basis, states ", state_names(qss), ") ──")
println("A ="); display(qss.A)
println("B ="); display(qss.B)
println("C ="); display(qss.C)
println("D = I(8)")
println("\ninputs ", input_names(qss))

# ═══════════════════════════════════════════════════════════════════════════
# 2. Parameters
# ═══════════════════════════════════════════════════════════════════════════
# Stated in the main text: κ, Ωα, Γ_BA, Sφ̇φ̇(Ω) at gain g=1, T = room temperature.
# Everything else is in the Supplementary Information, which was not available;
# the remaining values are inferred from numbers quoted in the main text (see README).

const ħ = 1.054571817e-34
const kB = 1.380649e-23
const Ω0 = 2π * 1.08e6           # libration frequency (main text)
const κ0 = 2π * 330e3            # cavity FWHM energy decay rate (main text)
const ΓBA = 2π * 0.5e3           # free-space back-action heating, fit value (main text, Fig. 3)
const Tbath = 295.0
const nth = 1 / (exp(ħ * Ω0 / (kB * Tbath)) - 1)
const Γgas = 2π * 10.0           # gas heating γg·n_th: ASSUMED (not stated); negligible vs Γ_BA
const γg0 = Γgas / nth
const Γext = ΓBA + Γgas          # position-independent heating
const ncs = (κ0 / (4Ω0))^2       # cavity back-action limit, resolved sideband

# Sideband rates of the linearized coupling H = g(d+d†)(b+b†), Δ = ω_c − ω_tw.
Aminus(gc, Δc) = gc^2 * κ0 / (κ0^2 / 4 + (Δc - Ω0)^2)   # anti-Stokes (cooling)
Aplus(gc, Δc) = gc^2 * κ0 / (κ0^2 / 4 + (Δc + Ω0)^2)    # Stokes (heating)
Γopt_wc(gc, Δc) = Aminus(gc, Δc) - Aplus(gc, Δc)
g_for(γopt) = sqrt(γopt / Γopt_wc(1.0, Ω0))

# Elastic intracavity amplitude from the coherent-scattering drive E(a+a†):
# α̇ = −(iΔ+κ/2)α − iE → α = −iE/(iΔ+κ/2). SLHQS rejects the linear drive term,
# so α is computed here and passed into L[pn] as numbers.
αss(E, Δc) = -im * E / (im * Δc + κ0 / 2)
χc(ω, Δc) = 1 / (κ0 / 2 + im * (ω + Δc))
# Phase-noise heating rate (hand derivation, README "Verification"):
# Γφ = g² Sφ |α χc(Ω) − α* χc(−Ω)*|²
Γφ_wc(gc, α, S, Δc) = gc^2 * S * abs2(α * χc(Ω0, Δc) - conj(α * χc(-Ω0, Δc)))

# Laser frequency noise. Paper: Sφ̇φ̇(Ωα) ≈ 0.01 Hz²/Hz at gain g = 1. Read as a
# one-sided PSD of φ̇/2π; two-sided in rad²/s for ⟨φ̇(t)φ̇(t')⟩ = Sφ δ(t−t').
const Sφ1 = 0.01 * (2π)^2 / 2
const Gfb = 10.0                 # noise-eater loop: Sφ(g) = Sφ(0)/(1+G g)², ASSUMED (≈20.8 dB at g=1)
Sφ_of(gain) = Sφ1 * (1 + Gfb)^2 / (1 + Gfb * gain)^2

# Particle 2 (Fig. 3, with noise eater): γopt at the antinode and Δ = Ω chosen so
# that the g=1 data sit near the back-action limit; elastic amplitude chosen so the
# g = 0.2 curve has its minimum at k·y_eq = 0.2π (paper text).
const γ2 = 2π * 15e3
const g2 = g_for(γ2)
const s02 = sin(0.2π)
# Γφ(antinode, g=0.2) = Γext / s⁴ puts the minimum of n(y) at s02
const E2 = let target = Γext / s02^4, α1 = αss(1.0, Ω0)
    sqrt(target / Γφ_wc(g2, α1, Sφ_of(0.2), Ω0))
end
# Particle 1 (Fig. 2 and Fig. 3a circles, no noise eater, g = 0): minimum n = 0.5
# at k·y_eq = 0.1π (paper text). Then Γφ(0.1π) = Γext and n_min = 2Γext/γopt(0.1π) + ncs.
const s01 = sin(0.1π)
const γ1 = 2Γext / ((0.5 - ncs) * s01^2)
const g1 = g_for(γ1)
const E1 = let target = Γext / s01^4, α1 = αss(1.0, Ω0)
    sqrt(target / Γφ_wc(g1, α1, Sφ_of(0.0), Ω0))
end

@printf("\n── Parameters ──\n")
@printf("n_th = %.3g, Γgas/2π = %.1f Hz (assumed), Γ_BA/2π = %.2f kHz, (κ/4Ω)² = %.4f\n", nth, Γgas / 2π, ΓBA / 2π / 1e3, ncs)
@printf("particle 1: γopt(antinode)/2π = %.1f kHz, g0/2π = %.1f kHz, |α(antinode, Δ=Ω)|² = %.3g\n", γ1 / 2π / 1e3, g1 / 2π / 1e3, abs2(αss(E1, Ω0)))
@printf("particle 2: γopt(antinode)/2π = %.1f kHz, g0/2π = %.1f kHz, |α(antinode, Δ=Ω)|² = %.3g\n", γ2 / 2π / 1e3, g2 / 2π / 1e3, abs2(αss(E2, Ω0)))
@printf("Sφ two-sided at g=1: %.3g rad²/s; g=0: %.3g rad²/s\n", Sφ_of(1.0), Sφ_of(0.0))

struct Particle
    g0::Float64
    E0::Float64
end
P1 = Particle(g1, E1)
P2 = Particle(g2, E2)

# Parameter dictionary for SLHQS substitute. y = k·y_eq; coupling and elastic
# drive both scale with the cavity mode function sin(k y_eq).
function values(P::Particle; Δc = Ω0, y = π / 2, gain = 0.0, Sscale = 1.0, ΓBAv = ΓBA)
    s = sin(y)
    α = αss(P.E0 * s, Δc)
    return Dict(Δ => Δc, Ωm => Ω0, g => P.g0 * s, κ => κ0, Sφ => Sscale * Sφ_of(gain),
                αr => real(α), αi => imag(α), μ => 2ΓBAv, γg => γg0)
end

# Symmetrized input noise per port, quadrature basis: (n + ½) I₂
const Nin = Diagonal([0.5, 0.5, 0.5, 0.5, 0.5, 0.5, nth + 0.5, nth + 0.5])
const nin_ports = [0.0, 0.0, 0.0, nth]

# ═══════════════════════════════════════════════════════════════════════════
# 3. Steady state: Lyapunov equation A V + V Aᵀ + B N Bᵀ = 0
# ═══════════════════════════════════════════════════════════════════════════
function steady(vals)
    nq = substitute(qss, vals)
    A, B = nq.A, nq.B
    V = lyap(A, B * Nin * B')
    Vm = V[3:4, 3:4]
    n = (Vm[1, 1] + Vm[2, 2] - 1) / 2
    purity = 1 / (2 * sqrt(det(Vm)))
    λ = eigvals(A)
    # mechanical-like eigenvalue: the slowest-decaying one with positive frequency
    # (at Δ ≈ Ω the cavity eigenvalue also sits near ±iΩ, so frequency alone is ambiguous)
    up = findall(x -> imag(x) > 0, λ)
    k = up[argmin(abs.(real.(λ[up])))]
    γeff = -2 * real(λ[k])
    Ωeff = abs(imag(λ[k]))
    return (; n, purity, γopt = γeff - γg0, Ωeff, V, A, B)
end

# Weak-coupling (rate-equation) occupation: independent closed form
function n_weak(P::Particle; Δc = Ω0, y = π / 2, gain = 0.0, Sscale = 1.0, ΓBAv = ΓBA)
    s = sin(y)
    gc = P.g0 * s
    α = αss(P.E0 * s, Δc)
    Γφ = Γφ_wc(gc, α, Sscale * Sφ_of(gain), Δc)
    return (γg0 * nth + ΓBAv + Γφ + Aplus(gc, Δc)) / (γg0 + Γopt_wc(gc, Δc))
end

# ═══════════════════════════════════════════════════════════════════════════
# 4. Spectra from the SLHQS transfer function (annihilation-creation basis)
# ═══════════════════════════════════════════════════════════════════════════
# SLHQS evaluates at s = iω, so the e^{+iωt} component: an annihilation operator's
# content at optical offset δ from the tweezer is at ω = −δ. For an output operator
# O = Σ_j T_{O,a_j} a_j + T_{O,a_j†} a_j†, the normally ordered spectrum at offset δ is
#   S_N(δ) = Σ_j n_j |T_{O,a_j}(−δ)|² + (n_j+1) |T_{O,a_j†}(−δ)|².
function output_spectrum(vals, δs; out = "fs_a")
    nq = substitute(qac, vals)
    T = transfer_function(nq, -collect(δs))
    S = zeros(length(δs))
    for (j, p) in enumerate(ports)
        S .+= nin_ports[j] .* abs2.(T[out, p * "_a"]) .+ (nin_ports[j] + 1) .* abs2.(T[out, p * "_adag"])
    end
    return S
end

# Libration q = b + b† (α/α_zpf): one-sided symmetrized PSD per Hz, ∫ S df = ⟨q²⟩ = 2n+1
function libration_psd(vals, fs)
    nq = substitute(qac, vals)
    ω = 2π .* collect(fs)
    Tp = transfer_function(nq, ω)
    Tm = transfer_function(nq, -ω)
    S = zeros(length(fs))
    for T in (Tp, Tm), (j, p) in enumerate(ports)
        qa = T[:lib_a, p * "_a"] .+ T[:lib_adag, p * "_a"]
        qd = T[:lib_a, p * "_adag"] .+ T[:lib_adag, p * "_adag"]
        S .+= nin_ports[j] .* abs2.(qa) .+ (nin_ports[j] + 1) .* abs2.(qd)
    end
    return S
end

# ═══════════════════════════════════════════════════════════════════════════
# 5. Verification
# ═══════════════════════════════════════════════════════════════════════════
println("\n── Verification ──")

# (a) drift and diffusion from hand-written Heisenberg-Langevin equations
function hand_AD(vals)
    v(k) = Float64(vals[k])
    Δc, Ω, gc, κc, S, ar, ai, μc, γ = v(Δ), v(Ωm), v(g), v(κ), v(Sφ), v(αr), v(αi), v(μ), v(γg)
    A = [-κc/2   Δc     0      0
         -Δc    -κc/2  -2gc    0
          0      0     -γ/2    Ω
         -2gc    0     -Ω     -γ/2]
    D = zeros(4, 4)
    D[1, 1] = D[2, 2] = κc / 2
    D[1:2, 1:2] .+= 2S .* [ai^2 -ai*ar; -ai*ar ar^2]   # L = √(2S)(αr X + αi P)
    D[4, 4] += μc                                       # L = √μ X_m
    D[3, 3] += γg0 * (nth + 0.5); D[4, 4] += γg0 * (nth + 0.5)
    return A, D
end
# Lyapunov by vectorization (independent of LinearAlgebra.lyap)
lyap_kron(A, D) = reshape(-(kron(I(4), A) + kron(A, I(4))) \ vec(D), 4, 4)

vals_chk = values(P1; Δc = 2π * 1.0e6, y = 0.1π, gain = 0.0)
st = steady(vals_chk)
Ah, Dh = hand_AD(vals_chk)
Vh = lyap_kron(Ah, Dh)
resA = maximum(abs.(st.A .- Ah))
resD = maximum(abs.(st.B * Nin * st.B' .- Dh)) / maximum(abs.(Dh))
resV = maximum(abs.(st.V .- Vh)) / maximum(abs.(Vh))
@printf("    cavity covariance at this point: V_xx = %.3f, V_pp = %.3f (vacuum 0.5): phase-noise drive makes it non-thermal\n", st.V[1, 1], st.V[2, 2])
@printf("(a) |A_SLHQS − A_hand|max = %.2e rad/s; rel |BNBᵀ − D_hand| = %.2e; rel |V − V_hand| = %.2e\n", resA, resD, resV)

# (b) QuantumOptics master equation steady state at two points
function n_master(vals; Nc, Nm)
    sc = 2π * 1e3                       # work in units of 2π·kHz
    v(k) = Float64(vals[k]) / sc
    bc = FockBasis(Nc); bm = FockBasis(Nm)
    d = destroy(bc) ⊗ one(bm); bb = one(bc) ⊗ destroy(bm)
    α = complex(Float64(vals[αr]), Float64(vals[αi]))
    Hq = v(Δ) * dagger(d) * d + v(Ωm) * dagger(bb) * bb + v(g) * (d + dagger(d)) * (bb + dagger(bb))
    J = [sqrt(v(κ)) * d,
         sqrt(v(Sφ)) * (conj(α) * d + α * dagger(d)),
         sqrt(v(μ)) * (bb + dagger(bb)) / sqrt(2),
         sqrt(γg0 / sc * (nth + 1)) * bb,
         sqrt(γg0 / sc * nth) * dagger(bb)]
    # sparse Arpack fails to converge here; dense Liouvillian (dim (Nc+1)²(Nm+1)²)
    ρ = steadystate.eigenvector(dense(Hq), dense.(J))
    return real(expect(dagger(bb) * bb, ρ))
end
# P1 has a strongly phase-noise-driven (non-thermal) cavity state, so it needs a larger cavity cutoff
for (lbl, vv, P, kw, cut) in (("P2 antinode, Δ=Ω, gain 1", values(P2; gain = 1.0), P2, (; gain = 1.0), (3, 7)),
                              ("P1 0.1π, Δ=Ω, gain 0", values(P1; y = 0.1π), P1, (; y = 0.1π), (7, 7)))
    nl = steady(vv).n
    t = @elapsed nm = n_master(vv; Nc = cut[1], Nm = cut[2])
    nw = n_weak(P; kw...)
    @printf("(b) %s: n_Lyapunov = %.5f, n_master = %.5f (rel %.1e, %.1f s), n_weak-coupling = %.5f (rel %.1e)\n",
            lbl, nl, nm, abs(nm - nl) / nl, t, nw, abs(nw - nl) / nl)
end

# (c) sideband asymmetry of the SLHQS heterodyne spectrum vs n/(n+1) from Lyapunov
function sideband_ratio(vals, st)
    w = 20 * st.γopt
    δS = range(-st.Ωeff - w, -st.Ωeff + w; length = 4001)
    δA = range(st.Ωeff - w, st.Ωeff + w; length = 4001)
    aS = sum(output_spectrum(vals, δS)); aA = sum(output_spectrum(vals, δA))
    return aA / aS
end
for Δc in 2π .* (0.8e6, 1.1e6)
    vv = values(P1; Δc, y = 0.1π)
    s_ = steady(vv)
    r = sideband_ratio(vv, s_)
    @printf("(c) Δ/2π = %.1f MHz: a_aS/a_S = %.4f, n/(n+1) = %.4f (n = %.3f); inferred n = %.3f\n",
            Δc / 2π / 1e6, r, s_.n / (s_.n + 1), s_.n, r / (1 - r))
end

# (d) heterodyne spectrum vs hand Lorentzian (μ/2)[n L(δ−Ω') + (n+1) L(δ+Ω')]
let vv = values(P1; Δc = 2π * 0.9e6, y = 0.1π), s_ = steady(vv)
    δ = vcat(range(-s_.Ωeff - 5e4, -s_.Ωeff + 5e4; length = 801), range(s_.Ωeff - 5e4, s_.Ωeff + 5e4; length = 801))
    Sp = output_spectrum(vv, δ)
    Lz(x) = s_.γopt + γg0 ≈ 0 ? 0.0 : (s_.γopt + γg0) / (x^2 + (s_.γopt + γg0)^2 / 4)
    Sh = ΓBA .* (s_.n .* Lz.(δ .- s_.Ωeff) .+ (s_.n + 1) .* Lz.(δ .+ s_.Ωeff))
    @printf("(d) heterodyne S_N vs Lorentzian, Δ/2π = 0.9 MHz: max rel. dev. within ±50 kHz of peaks = %.2e (peak S_N = %.3g)\n",
            maximum(abs.(Sp .- Sh)) / maximum(Sp), maximum(Sp))
end

# ═══════════════════════════════════════════════════════════════════════════
# 6. Breadboard: Fabry-Perot cavity lineshape
# ═══════════════════════════════════════════════════════════════════════════
# The cavity length is not given in the main text: L = 10 mm ASSUMED, two equal
# mirrors with transmission chosen so the FWHM is κ/2π = 330 kHz.
const Lcav = 10e-3
const cl = 2.99792458e8
fsr = cl / (2Lcav)
Fin = fsr / (κ0 / 2π)
# FWHM of a symmetric lossless FP: κ = (c/2L)·(2/π)·asin((1−R)/(2√R))·2π → solve for R
R = let
    x = sin(π / 2 * (κ0 / 2π) / fsr)       # (1−R)/(2√R) = sin(π·FWHM/(2·FSR))
    # solve (1−R) = 2x√R  →  √R = −x + √(x²+1)
    (-x + sqrt(x^2 + 1))^2
end
Tm = 1 - R
θcav(Δc) = Δc * Lcav / cl         # puts the resonance at offset δ = Δ from the tweezer
function fp_transmission(Δc, δs)
    sys = build_network(FP; overrides = Dict("ITM" => Dict("T" => Tm), "ETM" => Dict("T" => Tm),
                                             "CAV" => Dict("L" => Lcav, "θ" => θcav(Δc))))
    G = Breadboard.freqresp(sys, collect(δs))
    return abs2.(G[2, 1, :])
end
let δ = range(-2.5e6, 2.5e6; length = 20001) .* 2π
    Tr = fp_transmission(2π * 0.8e6, δ)
    above = δ[Tr .>= maximum(Tr) / 2]
    fwhm = (last(above) - first(above)) / 2π
    pk = δ[argmax(Tr)] / 2π
    @printf("\nBreadboard FP (L = %.0f mm assumed, T = %.3g ppm each, finesse %.0f): peak at %.4f MHz (Δ = 0.8), FWHM = %.1f kHz (κ/2π = 330)\n",
            Lcav * 1e3, Tm * 1e6, Fin, pk / 1e6, fwhm / 1e3)
end
try
    render(FP, joinpath(FIG, "diagram_cavity.png"); overrides = Dict("CAV" => Dict("L" => Lcav)))
    println("Breadboard diagram written")
catch err
    println("Breadboard render failed: ", sprint(showerror, err)[1:min(end, 200)])
end

# ═══════════════════════════════════════════════════════════════════════════
# 7. Figures
# ═══════════════════════════════════════════════════════════════════════════
set_theme!(fontsize = 13)
const C1, C2, C3 = Makie.wong_colors()[1], Makie.wong_colors()[2], Makie.wong_colors()[3]

# ── Fig. 2 ───────────────────────────────────────────────────────────────────
Δlist = 2π .* [0.8e6, 0.9e6, 1.0e6, 1.1e6]
y1 = 0.1π
# detection efficiency of the backward heterodyne: set so that the Stokes peak at
# Δ = 0.8 MHz is 1.5 × shot noise (ASSUMED; heights for other Δ are predictions)
st08 = steady(values(P1; Δc = Δlist[1], y = y1))
pk08 = output_spectrum(values(P1; Δc = Δlist[1], y = y1), [-st08.Ωeff])[1]
ηdet = 0.5 / pk08
@printf("\nFig. 2: η_det = %.3f\n", ηdet)

fig2 = Figure(size = (1100, 720))
# (a) full heterodyne spectrum at Δ = 0.8 MHz with the cavity lineshape
axa = Axis(fig2[1, 1:2], xlabel = "(ω − ω_LO)/2π (MHz)", ylabel = "S_het / S_sn",
           title = "Fig. 2a  heterodyne spectrum, Δ/2π = 0.8 MHz, k·y_eq = 0.1π")
δfull = 2π .* vcat(range(-1.5e6, 1.5e6; length = 3001),
                   range(-st08.Ωeff / 2π - 1e4, -st08.Ωeff / 2π + 1e4; length = 801),
                   range(st08.Ωeff / 2π - 1e4, st08.Ωeff / 2π + 1e4; length = 801)) |> sort
Sfull = 1 .+ ηdet .* output_spectrum(values(P1; Δc = Δlist[1], y = y1), δfull)
lines!(axa, δfull ./ 2π ./ 1e6, Sfull, color = :black, label = "SLHQS heterodyne (fs port)")
Tr = fp_transmission(Δlist[1], δfull)
lines!(axa, δfull ./ 2π ./ 1e6, 1 .+ 0.45 .* Tr ./ maximum(Tr), color = C1, linestyle = :dash, label = "cavity (Breadboard FP, scaled)")
lor = @. (κ0^2 / 4) / ((δfull - Δlist[1])^2 + κ0^2 / 4)
lines!(axa, δfull ./ 2π ./ 1e6, 1 .+ 0.45 .* lor, color = C2, linestyle = :dot, label = "cavity (SLH κ Lorentzian, scaled)")
vspan!(axa, [-st08.Ωeff / 2π / 1e6 - 0.03, st08.Ωeff / 2π / 1e6 - 0.03], [-st08.Ωeff / 2π / 1e6 + 0.03, st08.Ωeff / 2π / 1e6 + 0.03], color = (:gray, 0.2))
xlims!(axa, -1.5, 1.5); ylims!(axa, 0.95, 1.6)
axislegend(axa, position = :lt, framevisible = false)

# (b) Stokes / anti-Stokes zooms, offset vertically, frequency relative to each peak
axS = Axis(fig2[2, 1], xlabel = "δω_S/2π (kHz)", ylabel = "S_het/S_sn (offset by Δ step)", title = "Fig. 2b  Stokes")
axA = Axis(fig2[2, 2], xlabel = "δω_aS/2π (kHz)", title = "Fig. 2b  anti-Stokes")
fz = range(-5e3, 5e3; length = 801)
for (i, Δc) in enumerate(Δlist)
    vv = values(P1; Δc, y = y1)
    s_ = steady(vv)
    off = 0.6 * (length(Δlist) - i)
    SS = 1 .+ ηdet .* output_spectrum(vv, -s_.Ωeff .+ 2π .* fz)
    SA = 1 .+ ηdet .* output_spectrum(vv, s_.Ωeff .+ 2π .* fz)
    lines!(axS, fz ./ 1e3, SS .+ off, color = Makie.wong_colors()[i])
    lines!(axA, fz ./ 1e3, SA .+ off, color = Makie.wong_colors()[i])
    text!(axA, -4.8, off + 1.12, text = @sprintf("Δ/2π = %.1f MHz, n = %.2f", Δc / 2π / 1e6, s_.n), fontsize = 11)
end

# (c) occupation vs detuning
axc = Axis(fig2[1:2, 3], xlabel = "Δ/2π (MHz)", ylabel = "n", title = "Fig. 2c  occupation vs detuning")
Δscan = 2π .* range(0.75e6, 1.45e6; length = 141)
nΔ = [steady(values(P1; Δc, y = y1)).n for Δc in Δscan]
nlo = [steady(values(P1; Δc, y = y1, Sscale = 0.7)).n for Δc in Δscan]
nhi = [steady(values(P1; Δc, y = y1, Sscale = 1.3)).n for Δc in Δscan]
nwc = [n_weak(P1; Δc, y = y1) for Δc in Δscan]
band!(axc, Δscan ./ 2π ./ 1e6, nlo, nhi, color = (C1, 0.3), label = "Sφ ×(0.7–1.3)")
lines!(axc, Δscan ./ 2π ./ 1e6, nΔ, color = C1, label = "SLHQS + Lyapunov")
lines!(axc, Δscan ./ 2π ./ 1e6, nwc, color = :black, linestyle = :dot, label = "rate equation")
hlines!(axc, [1.0], color = :gray, linestyle = :dash)
ylims!(axc, 0, 3)
axislegend(axc, position = :ct, framevisible = false)
iΔ = argmin(nΔ)
@printf("Fig. 2c: rate equation vs Lyapunov over the scan: max rel. dev. %.2e\n", maximum(abs.(nwc .- nΔ) ./ nΔ))
@printf("Fig. 2c: min n = %.3f at Δ/2π = %.3f MHz (paper: 0.5(3) at 1.13 MHz)\n", nΔ[iΔ], Δscan[iΔ] / 2π / 1e6)
for (Δc) in Δlist
    s_ = steady(values(P1; Δc, y = y1))
    @printf("   Δ/2π = %.1f MHz: n = %.3f, γopt/2π = %.2f kHz, optical spring (Ω_eff−Ω)/2π = %.2f kHz\n",
            Δc / 2π / 1e6, s_.n, s_.γopt / 2π / 1e3, (s_.Ωeff - Ω0) / 2π / 1e3)
end
save(joinpath(FIG, "fig2_sideband_thermometry.png"), fig2)

# ── Fig. 3 ───────────────────────────────────────────────────────────────────
fig3 = Figure(size = (1100, 760))
# (a) occupation vs position
ax3a = Axis(fig3[1, 1], xlabel = "k·y_eq (rad)", ylabel = "n", yscale = log10,
            title = "Fig. 3a  occupation vs position (Δ = Ω)", xticks = ([0, π / 4, π / 2], ["0", "π/4", "π/2"]))
ys = range(0.02π, π / 2; length = 120)
curves = [("particle 1, no noise eater", P1, 0.0, C1), ("particle 2, g = 0.2", P2, 0.2, C2), ("particle 2, g = 1", P2, 1.0, :black)]
for (lbl, P, gn, col) in curves
    ny = [steady(values(P; y, gain = gn)).n for y in ys]
    nyw = [n_weak(P; y, gain = gn) for y in ys]
    @printf("Fig. 3a %s: rate equation vs Lyapunov max rel. dev. %.2e\n", lbl, maximum(abs.(nyw .- ny) ./ ny))
    lines!(ax3a, ys, ny, color = col, label = lbl)
    i = argmin(ny)
    @printf("Fig. 3a %s: min n = %.3f at k·y = %.3fπ\n", lbl, ny[i], ys[i] / π)
end
nBA = [steady(values(P2; y, Sscale = 0.0)).n for y in ys]
lines!(ax3a, ys, nBA, color = :black, linestyle = :dash, label = "back-action limit (Sφ = 0)")
@printf("Fig. 3a back-action limit at antinode: n = %.4f\n", nBA[end])
ylims!(ax3a, 0.02, 20)
axislegend(ax3a, position = :rt, framevisible = false, labelsize = 11)

# (b) libration PSD for gains 0, 0.2, 1 at the antinode
ax3b = Axis(fig3[1, 2], xlabel = "Ω/2π (MHz)", ylabel = "S_αα (α_zpf² Hz⁻¹)",
            title = "Fig. 3b  libration spectrum, antinode")
Ωe2 = steady(values(P2; gain = 1.0)).Ωeff / 2π
fb = range(Ωe2 - 40e3, Ωe2 + 40e3; length = 1601)
for (gn, col) in ((0.0, C1), (0.2, C2), (1.0, :black))
    vv = values(P2; gain = gn)
    Sq = libration_psd(vv, fb)
    lines!(ax3b, fb ./ 1e6, Sq, color = col, label = "g = $gn, n = $(round(steady(vv).n, sigdigits = 2))")
    @printf("Fig. 3b g = %.1f: peak S_αα = %.3g α_zpf²/Hz, n = %.3f\n", gn, maximum(Sq), steady(vv).n)
end
axislegend(ax3b, position = :rt, framevisible = false)

# (c) occupation vs gain at antinode, Δ = Ω
gains = range(0, 1; length = 101)
ng = [steady(values(P2; gain = gn)).n for gn in gains]
nglo = [steady(values(P2; gain = gn, ΓBAv = 2π * 0.4e3)).n for gn in gains]
nghi = [steady(values(P2; gain = gn, ΓBAv = 2π * 0.6e3)).n for gn in gains]
nBAg = steady(values(P2; Sscale = 0.0)).n
ax3c = Axis(fig3[2, 1], xlabel = "g", ylabel = "n", yscale = log10, title = "Fig. 3c  occupation vs noise-eater gain")
band!(ax3c, gains, nglo, nghi, color = (C1, 0.3))
lines!(ax3c, gains, ng, color = C1, label = "model (band: Γ_BA = 0.4–0.6 kHz)")
hlines!(ax3c, [nBAg], color = :black, linestyle = :dash, label = "back-action limit")
axislegend(ax3c, position = :rt, framevisible = false)
@printf("Fig. 3c: n(g=0) = %.2f, n(g=0.2) = %.3f, n(g=1) = %.4f (paper lowest 0.04(1)); purity(g=1) = %.3f (1/(2n+1) = %.3f)\n",
        ng[1], ng[21], ng[end], steady(values(P2; gain = 1.0)).purity, 1 / (2ng[end] + 1))

# (d) rates vs gain
γg_ = [steady(values(P2; gain = gn)).γopt for gn in gains]
ax3d = Axis(fig3[2, 2], xlabel = "g", ylabel = "rate/2π (kHz)", yscale = log10, title = "Fig. 3d  γopt and Γ = n·γopt")
lines!(ax3d, gains, γg_ ./ 2π ./ 1e3, color = C1, label = "γopt")
lines!(ax3d, gains, ng .* γg_ ./ 2π ./ 1e3, color = :red, label = "Γ = n γopt")
hlines!(ax3d, [ΓBA / 2π / 1e3], color = :black, linestyle = :dash, label = "Γ_BA")
axislegend(ax3d, position = :rt, framevisible = false)
@printf("Fig. 3d: γopt/2π = %.2f kHz (flat to %.1e), Γ(g=1)/2π = %.3f kHz\n", γg_[end] / 2π / 1e3,
        (maximum(γg_) - minimum(γg_)) / (sum(γg_) / length(γg_)), ng[end] * γg_[end] / 2π / 1e3)
save(joinpath(FIG, "fig3_position_phase_noise.png"), fig3)

println("\nFigures written to ", FIG)
