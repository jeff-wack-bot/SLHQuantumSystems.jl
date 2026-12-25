# Buonanno & Chen, "Signal recycled laser-interferometer gravitational-wave detectors as
# optical springs", PRD 65, 042001 (2002).
#
# Run from the project root: julia --project=examples/papers examples/papers/buonanno_chen_2002/model.jl
# Builds the SLHQS model (slh_model.jl), checks it against the paper's closed forms
# (closedforms.jl), reproduces Figs. 5, 7, 8, 10, draws the extra noise curve, and checks
# the single-mode approximation against Breadboard's delay network (breadboard_model.jl).

using LinearAlgebra, Printf
using CairoMakie

const HERE = @__DIR__
const FIGS = joinpath(HERE, "figures")
mkpath(FIGS)
include(joinpath(HERE, "closedforms.jl"))
include(joinpath(HERE, "slh_model.jl"))
include(joinpath(HERE, "breadboard_model.jl"))

const P = BCParams()
const γ = γarm(P)
const I_SQL = ISQL(P)
@printf("γ = %.1f s⁻¹ (paper: 619), I_SQL = %.3g W (paper: ≈ 1e4), ω0 = %.4g rad/s\n", γ, I_SQL, ω0(P))

timed(f, label) = (t = time(); r = f(); @printf("[%s: %.1f s]\n", label, time() - t); flush(stdout); r)

# ── 1. SLH model ──────────────────────────────────────────────────────────────────────
slh = timed(build_slh, "build SLH (concatenate + 2 feedbackreduce)")
println("\nReduced SLH: inputs $(slh.inputs), outputs $(slh.outputs)")
println("S = ", slh.S)
println("L = ", slh.L)
println("H = ", slh.H)

qss = timed(() -> QuantumStateSpace(slh), "QuantumStateSpace (symbolic)")
println("\nstates  ", state_names(qss))
println("inputs  ", input_names(qss))
println("outputs ", output_names(qss))

# Fig. 5 point: ρ = 0.9, φ = π/2 - 0.47, I0 = I_SQL
const ρ0, φ0 = 0.9, π / 2 - 0.47
nq0 = timed(() -> numeric_qss(qss, P; I0 = I_SQL, ρ = ρ0, φ = φ0), "first substitute")
println("\nNumeric ABCD at ρ = 0.9, φ = π/2 - 0.47, I0 = I_SQL (states cav_x, cav_p, tm_x, tm_p):")
for (n, M) in zip("ABCD", (nq0.A, nq0.B, nq0.C, nq0.D))
    println(n, " = "); show(stdout, "text/plain", round.(M; sigdigits = 5)); println()
end

# The reduced cavity block [-κ/2 Δ; -Δ -κ/2] against the free resonances Ω± of Eq. (3.21)
κeff = -2nq0.A[1, 1]; Δeff = nq0.A[1, 2]
Ωp, Ωm = Ωpm(γ, ρ0, φ0)
@printf("\nreduced mode: κ/2 = %.6f s⁻¹ (−Im Ω± = %.6f), Δ = %.6f s⁻¹ (−Re Ω+ = %.6f)\n",
        κeff / 2, -imag(Ωp), Δeff, -real(Ωp))

# ── 2. Verification against the closed forms ──────────────────────────────────────────
f = exp10.(range(log10(5), log10(5000), 400)); ω = 2π .* f
T0, χ0, Rff0 = responses(nq0, ω, P)
rel(a, b) = maximum(abs.(a .- b) ./ abs.(b))
println("\nVerification (max relative residual over 5 Hz–5 kHz):")
@printf("  R_FF(Ω) from SLHQS closed-loop χ vs Eq. (3.26):            %.2e\n",
        rel(Rff0, RFF.(ω, I_SQL, ρ0, φ0, Ref(P))))
for ζ in (0.0, π / 2, 1.0)
    Sh = strain_noise(T0, ω, ζ, P)
    @printf("  S_h, ζ = %.3f: vs Eqs. (3.17)-(3.29),(4.4): %.2e   vs BC 2001 closed form: %.2e\n",
            ζ, rel(Sh, Sh_paper.(ω, I_SQL, ρ0, φ0, ζ, Ref(P))), rel(Sh, Sh_BC2001.(ω, I_SQL, ρ0, φ0, ζ, Ref(P))))
end
# R_ZF(Ω): the output response to the mirror coordinate, Z = R_ZF x. From the state space,
# out/F_ext = R_ZF χ, so R_ZF = (out/F_ext)/χ
for ζ in (0.0, π / 2)
    outF = conj.(sin(ζ) .* T0["src_b_x", :arm_tm_p] .+ cos(ζ) .* T0["src_b_p", :arm_tm_p]) ./ P.ħ
    @printf("  R_ZF, ζ = %.3f vs Eqs. (3.27)-(3.29):                      %.2e\n", ζ,
            rel(outF ./ χ0, RZF.(ω, I_SQL, ρ0, φ0, ζ, Ref(P))))
end

# resonances against the quartic (4.7) over the whole Fig. 8 φ range
let worst = 0.0
    for φ in range(0.02, π - 0.02, 60), I0 in (0.01, 0.3, 1.0) .* I_SQL
        Ωs = resonances(numeric_qss(qss, P; I0, ρ = ρ0, φ))
        Ωq = resonances_quartic(I0, ρ0, φ, P)
        worst = max(worst, maximum(minimum(abs.(z .- Ωq)) for z in Ωs) / γ)  # nearest root
    end
    @printf("  resonances (eigvals of A) vs roots of Eq. (4.7), 180 points: max |ΔΩ|/γ = %.2e\n", worst)
end

# ── 3. Figure 5: R_FF amplitude and phase ─────────────────────────────────────────────
let
    fig = Figure(size = (900, 360))
    ax1 = Axis(fig[1, 1]; xscale = log10, xlabel = "f (Hz)", ylabel = "ln|R_FF| (arb. units)",
               title = "Fig. 5 (left): ρ = 0.9, φ = π/2 − 0.47")
    ax2 = Axis(fig[1, 2]; xscale = log10, xlabel = "f (Hz)", ylabel = "Arg(R_FF) (deg)",
               title = "Fig. 5 (right)", yticks = -180:30:0)
    # The paper's "log" is the natural log: its curve falls by ≈ 5.3 from the peak to 1.3 kHz,
    # which is ln of the ratio (log₁₀ would be 2.2). Arbitrary units: the peak is put at the
    # paper's level, ≈ -0.75.
    off = -0.75 - maximum(log.(abs.(Rff0)))
    lines!(ax1, f, log.(abs.(Rff0)) .+ off; color = :navy, label = "SLHQS")
    scatter!(ax1, f[1:12:end], log.(abs.(RFF.(ω[1:12:end], I_SQL, ρ0, φ0, Ref(P)))) .+ off;
             color = :black, markersize = 4, label = "Eq. (3.26)")
    ph = rad2deg.(angle.(Rff0)); ph[ph .> 1] .-= 360
    lines!(ax2, f, ph; color = :red)
    xlims!(ax1, 5, 5000); ylims!(ax1, -6, 0); xlims!(ax2, 5, 5000); ylims!(ax2, -180, 0)
    axislegend(ax1; position = :lb)
    save(joinpath(FIGS, "fig5_RFF.png"), fig)
    ipk = argmax(abs.(Rff0))
    k13 = argmin(abs.(f .- 1300))
    @printf("\nFig. 5: |R_FF| peak at %.1f Hz; ln(peak/5 Hz) = %.2f; ln(peak/1.3 kHz) = %.2f; phase −90° at %.1f Hz\n",
            f[ipk], log(abs(Rff0[ipk]) / abs(Rff0[1])), log(abs(Rff0[ipk]) / abs(Rff0[k13])),
            f[argmin(abs.(ph .+ 90))])
end

# ── 4. Root tracking for Figs. 7, 8, 10 ───────────────────────────────────────────────
# Follow the four resonances as I0 ramps from 1e-6 I_SQL to I0max; at the start the two
# "mechanical" ones are those closest to 0. Returns (I0s, Ω[k, j]) with j = 1, 2 mechanical.
function track(ρ, φ, I0max; n = 80, λ = 0.0, f = nothing)
    I0s = I0max .* exp10.(range(-6, 0, n))
    get(I0) = f === nothing ? resonances(numeric_qss(qss, P; I0, ρ, φ, λ)) : f(I0)
    Ω = zeros(ComplexF64, n, 4)
    r = get(I0s[1]); Ω[1, :] = r[sortperm(abs.(r))]
    perms = [[a, b, c, d] for a in 1:4, b in 1:4, c in 1:4, d in 1:4 if allunique((a, b, c, d))]
    for k in 2:n
        r = get(I0s[k])
        best = argmin(p -> sum(abs.(r[p] .- Ω[k-1, :])), perms)
        Ω[k, :] = r[best]
    end
    return I0s, Ω
end

# ── Figure 7: resonance shift with power ──────────────────────────────────────────────
let
    fig = Figure(size = (700, 520))
    ax = Axis(fig[1, 1]; xlabel = "Re(f) (Hz)", ylabel = "Im(f) (Hz)",
              title = "Fig. 7: resonances, ρ = 0.9, I0 from ~0 to I_SQL")
    hlines!(ax, 0; color = :black, linewidth = 0.8)
    println()
    for (φ, col, ls, lab) in ((π/2 - 0.47, :blue, :solid, "φ = π/2 − 0.47"), (π/2 + 0.47, :red, :dashdot, "φ = π/2 + 0.47"))
        I0s, Ω = track(0.9, φ, I_SQL; n = 120)
        F = Ω ./ 2π
        for j in 1:4
            lines!(ax, real.(F[:, j]), imag.(F[:, j]); color = col, linestyle = ls, label = j == 1 ? lab : nothing)
            scatter!(ax, [real(F[end, j])], [imag(F[end, j])]; color = col, marker = :rtriangle, markersize = 9)
        end
        q = resonances_quartic(I_SQL, 0.9, φ, P) ./ 2π
        scatter!(ax, real.(q), imag.(q); color = :black, marker = :circle, markersize = 5,
                 label = φ < π/2 ? "Eq. (4.7) at I_SQL" : nothing)
        @printf("Fig. 7, %s, I0 = I_SQL: mechanical f = %s Hz; optical f = %s Hz\n", lab,
                join([@sprintf("%.1f%+.1fi", real(z), imag(z)) for z in F[end, 1:2]], ", "),
                join([@sprintf("%.1f%+.1fi", real(z), imag(z)) for z in F[end, 3:4]], ", "))
    end
    text!(ax, -190, 60; text = "unstable half-plane"); text!(ax, -190, -70; text = "stable half-plane")
    xlims!(ax, -220, 220); ylims!(ax, -80, 80)
    axislegend(ax; position = :rt)
    save(joinpath(FIGS, "fig7_resonance_shift.png"), fig)
end

# ── Figure 8: instability growth vs detuning ──────────────────────────────────────────
let
    fig = Figure(size = (1000, 420))
    ax1 = Axis(fig[1, 1]; xlabel = "φ", ylabel = "Im(Ω)/γ", title = "Fig. 8 (left): ρ = 0.9, I0 = I_SQL")
    ax2 = Axis(fig[1, 2]; xlabel = "φ", ylabel = "Im(Ω)/γ", title = "Fig. 8 (right): mechanical, I0 = I_SQL")
    φs = range(0.005, π - 0.005, 300)
    opt = zeros(length(φs), 2); mech = zeros(length(φs), 2)
    for (i, φ) in enumerate(φs)
        _, Ω = track(0.9, φ, I_SQL; n = 60)
        mech[i, :] = sort(imag.(Ω[end, 1:2])); opt[i, :] = sort(imag.(Ω[end, 3:4]))
    end
    hlines!(ax1, 0; color = :black, linewidth = 0.8)
    for j in 1:2
        lines!(ax1, φs, opt[:, j] ./ γ; color = :darkred, label = j == 1 ? "optical resonance" : nothing)
        lines!(ax1, φs, mech[:, j] ./ γ; color = :green, linestyle = :dash, label = j == 1 ? "mechanical resonance" : nothing)
    end
    xlims!(ax1, 0, π); ylims!(ax1, -1, 1); axislegend(ax1; position = :lt)
    println()
    φr = range(1.0, 1.5, 120)
    for (ρ, col, ls) in ((0.8, :black, :solid), (0.9, :blue, :dash), (0.95, :red, :dashdot), (0.98, :green, :solid))
        g = [maximum(imag.(track(ρ, φ, I_SQL; n = 60)[2][end, 1:2])) / γ for φ in φr]
        lines!(ax2, φr, g; color = col, linestyle = ls, label = "ρ = $ρ")
        @printf("Fig. 8 right, ρ = %.2f: Im(Ω)/γ = %.3f at φ = 1.0, %.4f at φ = 1.5\n", ρ, g[1], g[end])
    end
    xlims!(ax2, 1, 1.5); ylims!(ax2, 0, 0.2); axislegend(ax2; position = :rt)
    im09 = mech[argmin(abs.(φs .- 1.0)), 2]
    @printf("Fig. 8: max mechanical Im Ω over φ ∈ (1, π/2), ρ = 0.9: %.1f s⁻¹ = %.3f γ\n", im09, im09 / γ)
    save(joinpath(FIGS, "fig8_instability.png"), fig)
end

# ── Figure 10: damped test mass (servo of Eq. 5.20), λ = 0.05 γ ──────────────────────
let
    λ = 0.05γ
    fig = Figure(size = (700, 520))
    ax = Axis(fig[1, 1]; xlabel = "Re(f) (Hz)", ylabel = "Im(f) (Hz)",
              title = "Fig. 10: ρ = 0.9, φ = π/2 − 0.47, λ = 0.05γ")
    hlines!(ax, 0; color = :black, linewidth = 0.8); vlines!(ax, 0; color = :black, linewidth = 0.8)
    println()
    for (λv, col, ls, lab) in ((0.0, :red, :solid, "uncontrolled"), (λ, :blue, :dash, "damped, λ = 0.05γ"))
        _, Ω = track(ρ0, φ0, I_SQL; n = 120, λ = λv)
        F = Ω ./ 2π
        for j in 1:4
            lines!(ax, real.(F[:, j]), imag.(F[:, j]); color = col, linestyle = ls, label = j == 1 ? lab : nothing)
            scatter!(ax, [real(F[end, j])], [imag(F[end, j])]; color = col, marker = :rtriangle, markersize = 9)
        end
        @printf("Fig. 10, %s, I0 = I_SQL: mechanical f = %s Hz\n", lab,
                join([@sprintf("%.1f%+.2fi", real(z), imag(z)) for z in F[end, 1:2]], ", "))
    end
    # check: roots of (Ω + iλ)²(Ω - Ω+)(Ω - Ω-) + I0γ³(Ω+ - Ω-)/(2 I_SQL) = 0, from 1 - R^C_xx R_FF = 0
    c0 = γ^3 / 2 * (Ωp - Ωm)
    pc = [c0 - λ^2 * Ωp * Ωm, 2im * λ * Ωp * Ωm + λ^2 * (Ωp + Ωm), Ωp * Ωm - 2im * λ * (Ωp + Ωm) - λ^2,
          2im * λ - (Ωp + Ωm)]                     # Ω⁴ + pc[4] Ω³ + pc[3] Ω² + pc[2] Ω + pc[1]
    comp = ComplexF64[0 0 0 -pc[1]; 1 0 0 -pc[2]; 0 1 0 -pc[3]; 0 0 1 -pc[4]]
    rq = eigvals(comp)
    rs = resonances(numeric_qss(qss, P; I0 = I_SQL, ρ = ρ0, φ = φ0, λ))
    @printf("Fig. 10 check: damped resonances vs 1 − R^C_xx R_FF = 0 (Eq. 5.18, 5.20): max |ΔΩ|/γ = %.2e\n",
            maximum(minimum(abs.(z .- rq)) for z in rs) / γ)
    text!(ax, -280, 15; text = "unstable half-plane"); text!(ax, -280, -37; text = "stable half-plane")
    xlims!(ax, -300, 300); ylims!(ax, -40, 20)
    axislegend(ax; position = :lb)
    save(joinpath(FIGS, "fig10_damped.png"), fig)
end

# ── Extra (not a figure of this paper): strain noise vs SQL ───────────────────────────
let
    fig = Figure(size = (700, 500))
    ax = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "f (Hz)", ylabel = "√S_h (1/√Hz)",
              title = "Quantum noise, I0 = I_SQL, ρ = 0.9, φ = π/2 − 0.47 (not a figure of this paper)")
    fe = exp10.(range(1, 4, 300)); ωe = 2π .* fe
    Te, _, _ = responses(nq0, ωe, P)
    for (ζ, col) in ((π/2, :blue), (π/2 - 0.47, :purple), (0.0, :orange))
        lines!(ax, fe, sqrt.(strain_noise(Te, ωe, ζ, P)); color = col, label = @sprintf("SLHQS, ζ = %.2f", ζ))
        scatter!(ax, fe[1:15:end], sqrt.(Sh_BC2001.(ωe[1:15:end], I_SQL, ρ0, φ0, ζ, Ref(P))); color = :black, markersize = 4)
    end
    # conventional interferometer (ρ = 0, φ = 0, ζ = 0) at the same power
    nqc = numeric_qss(qss, P; I0 = I_SQL, ρ = 0.0, φ = 0.0)
    Tc, _, _ = responses(nqc, ωe, P)
    lines!(ax, fe, sqrt.(strain_noise(Tc, ωe, 0.0, P)); color = :gray, linestyle = :dash, label = "conventional (ρ = 0)")
    lines!(ax, fe, hSQL.(ωe, Ref(P)); color = :black, label = "SQL")
    scatter!(ax, [NaN], [NaN]; color = :black, markersize = 4, label = "BC 2001 closed form")
    xlims!(ax, 10, 1e4); ylims!(ax, 3e-25, 1e-21)
    axislegend(ax; position = :rt)
    save(joinpath(FIGS, "extra_noise_vs_SQL.png"), fig)
end

# ── 5. Breadboard: delays vs the single-mode approximation ────────────────────────────
println()
bb = timed(() -> build_srifo(ρ0, φ0, P), "Breadboard build_network")
show(stdout, "text/plain", bb); println()
timed(() -> render(SRIFO, joinpath(FIGS, "diagram_breadboard.png")), "Breadboard render")
let
    fb = exp10.(range(log10(5), 4, 300)); ωb = 2π .* fb
    Rex = [RFF_exact(bb, Ω, I_SQL, P) for Ω in ωb]
    Rsm = RFF.(ωb, I_SQL, ρ0, φ0, Ref(P))
    _, _, Rslh = responses(nq0, ωb, P)
    Rex_bb = [reflection_exact(bb, Ω) for Ω in ωb]
    Rsm_refl = [[transpose(Z0(Ω, ρ0, φ0, π/2, P)); transpose(Z0(Ω, ρ0, φ0, 0.0, P))] for Ω in ωb]
    # mirrors fixed: I0 = 0 removes the optomechanical coupling (g = 0)
    Tb, _, _ = responses(numeric_qss(qss, P; I0 = 0.0, ρ = ρ0, φ = φ0), ωb, P)
    Rslh_refl = [conj.([Tb["src_b_x", "src_a_x"][k] Tb["src_b_x", "src_a_p"][k]; Tb["src_b_p", "src_a_x"][k] Tb["src_b_p", "src_a_p"][k]]) for k in eachindex(ωb)]
    @printf("SLHQS dark-port reflection vs Eqs. (3.17)-(3.18): max |Δ| = %.2e\n",
            maximum(maximum(abs.(a .- b)) for (a, b) in zip(Rslh_refl, Rsm_refl)))
    @printf("Breadboard (delays) vs single mode, dark-port reflection: max |Δ| = %.3f (5 Hz–10 kHz), %.4f below 1 kHz\n",
            maximum(maximum(abs.(a .- b)) for (a, b) in zip(Rex_bb, Rsm_refl)),
            maximum(maximum(abs.(a .- b)) for (a, b, x) in zip(Rex_bb, Rsm_refl, fb) if x < 1000))
    for fx in (10.0, 100.0, 190.0, 1000.0, 5000.0)
        k = argmin(abs.(fb .- fx))
        @printf("  dark-port reflection at %6.0f Hz: max |Δ| exact vs single mode = %.4f\n", fb[k],
                maximum(abs.(Rex_bb[k] .- Rsm_refl[k])))
    end
    for fx in (10.0, 100.0, 190.0, 1000.0, 5000.0)
        k = argmin(abs.(fb .- fx))
        @printf("  R_FF at %6.0f Hz: |exact/single-mode| = %.4f, Δphase = %+.2f°\n", fb[k],
                abs(Rex[k] / Rsm[k]), rad2deg(angle(Rex[k] / Rsm[k])))
    end
    # split the delay effect: the same network with a 1 cm SRC (arm delay only)
    bb0 = build_network(SRIFO; field = F2, overrides = Dict("SRM" => Dict("T" => 1 - ρ0^2),
                        "SRC" => Dict("θ" => φ0, "L" => 0.01)))
    for fx in (10.0, 190.0, 5000.0)
        @printf("  R_FF at %6.0f Hz with a 1 cm SRC: |exact/single-mode| = %.4f\n", fx,
                abs(RFF_exact(bb0, 2π * fx, I_SQL, P) / RFF(2π * fx, I_SQL, ρ0, φ0, P)))
    end
    @printf("  exact arm pole −c ln(1−T)/4L = %.1f s⁻¹ vs γ = Tc/4L = %.1f s⁻¹; exact/approx arm power = %.4f\n",
            -P.c * log(1 - P.T) / (4P.L), γ, Parm_exact(1.0, P) / (2 / P.T))
    # resonances with delays at I_SQL
    for (lab, z) in zip(("mechanical", "mechanical", "optical", "optical"), track(ρ0, φ0, I_SQL; n = 60)[2][end, :])
        ze = resonance_exact(bb, z, I_SQL, P)
        @printf("  %s resonance: single mode %.2f%+.2fi Hz, with delays %.2f%+.2fi Hz\n", lab,
                real(z) / 2π, imag(z) / 2π, real(ze) / 2π, imag(ze) / 2π)
    end

    fig = Figure(size = (1000, 420))
    ax1 = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "f (Hz)", ylabel = "|R_FF| (N/m)",
               title = "Optical spring: delays (Breadboard) vs single mode")
    lines!(ax1, fb, abs.(Rex); color = :black, label = "Breadboard, 4 km arm + 10 m SRC")
    lines!(ax1, fb, abs.(Rslh); color = :blue, linestyle = :dash, label = "SLHQS single mode")
    scatter!(ax1, fb[1:15:end], abs.(Rsm[1:15:end]); color = :red, markersize = 5, label = "Eq. (3.26)")
    axislegend(ax1; position = :lb)
    ax2 = Axis(fig[1, 2]; xscale = log10, xlabel = "f (Hz)", ylabel = "|R_FF| ratio, Breadboard / single mode",
               title = "Delays: ratio and difference")
    lines!(ax2, fb, abs.(Rex ./ Rsm); color = :black, label = "|R_FF| ratio (left axis)")
    ylims!(ax2, 0.9, 1.4)
    ax3 = Axis(fig[1, 2]; xscale = log10, yaxisposition = :right, ylabel = "max |Δ| of dark-port reflection",
               yticklabelcolor = :green, ylabelcolor = :green)
    hidespines!(ax3); hidexdecorations!(ax3)
    lines!(ax3, fb, [maximum(abs.(a .- b)) for (a, b) in zip(Rex_bb, Rsm_refl)]; color = :green)
    ylims!(ax3, 0, 0.15)
    axislegend(ax2; position = :lt)
    save(joinpath(FIGS, "check_delay_vs_single_mode.png"), fig)
end
println("\ndone")
