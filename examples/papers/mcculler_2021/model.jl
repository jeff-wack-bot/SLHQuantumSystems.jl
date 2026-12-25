# McCuller et al., "LIGO's quantum response to squeezed states", PRD 104, 062006 (2021).
# Quantum noise model of LIGO with squeezed injection, built with SLHQuantumSystems (squeezer,
# losses, coupled-cavity interferometer with radiation pressure on a free mass) and compared
# with Breadboard's DRFPMI model (optical response with delays).
#
# Run: julia --project=examples/papers examples/papers/mcculler_2021/model.jl

using CairoMakie, Printf
include("params.jl")
include("slh_model.jl")
include("metrics.jl")
include("breadboard_check.jl")

const FIG = joinpath(@__DIR__, "figures")
mkpath(FIG)
section(s) = println("\n", "="^8, " ", s, " ", "="^8)
relerr(a, b) = maximum(abs.(a .- b) ./ abs.(b))
timed(f, label) = (t = time(); r = f(); @printf("  [%s: %.1f s]\n", label, time() - t); r)

# Frequency grid [Hz], with 3 kHz on it (the θ reference of Fig. 3)
logrange_(a, b, n) = exp.(range(log(a), log(b); length = n))
const fgrid = sort(unique([collect(logrange_(10.0, 5000.0, 400)); 3000.0]))
const ωgrid = 2π .* fgrid
const i3k = findfirst(==(3000.0), fgrid)

# ------------------------------------------------------------------------------------------
section("1. Squeezer: squeezing_cavity convention against the threshold (Eq. 3)")
qsq = timed(() -> QuantumStateSpace(squeezing_cavity("sqz")), "QuantumStateSpace(squeezing_cavity)")
println("H = ", squeezing_cavity("sqz").H)
println("A = ", qsq.A)
for y in (0.3, 0.6, gain_from_e2r(SITES["LLO"].e2r), gain_from_e2r(SITES["LHO"].e2r))
    n = subsby(qsq, Dict("κ" => 1.0, "ϵ" => y / 2))          # ϵ = y·κ/2, threshold at ϵ = κ/2
    T = transfer_function(n, [1e-6])
    Vx = sum(abs2, T["out_x", "in"]); Vp = sum(abs2, T["out_p", "in"])
    @printf("  y=%.4f  e^{2r}: SLHQS %.6f  Eq.3 %.6f | e^{-2r}: SLHQS %.6f  Eq.3 %.6f\n",
        y, Vx, 1 + 4y / (1 - y)^2, Vp, 1 - 4y / (1 + y)^2)
end

# ------------------------------------------------------------------------------------------
section("2. Interferometer SLH and state space")
ifo = ifo_slh()
println("H = ", ifo.H)
println("L = ", ifo.L)
println("S = ", ifo.S)
qifo = timed(() -> QuantumStateSpace(ifo), "QuantumStateSpace(ifo)")
println("states ", state_names(qifo), "; inputs ", input_names(qifo))
println("A ="); display(qifo.A); println()
println("B ="); display(qifo.B); println()
println("C ="); display(qifo.C); println()
println("D ="); display(qifo.D); println()

qio = timed(() -> QuantumStateSpace(io_slh()), "QuantumStateSpace(inj loss + ifo + readout loss)")
full = timed(full_slh, "concatenate + feedbackreduce (squeezer chain)")
println("full chain: inputs ", full.inputs, "\n  outputs ", full.outputs)
println("  L[readout] = ", full.L[findfirst(==("ro_out1"), full.outputs)])
qfull = timed(() -> QuantumStateSpace(full), "QuantumStateSpace(full chain)")

# ------------------------------------------------------------------------------------------
section("3. Optical response against Eqs. (14), (44), (64)")
siteL = SITES["LLO"]
Tl = transfer_function(subsby(qifo, value_dict(siteL; detuned = false, lossy = false)), ωgrid)
r_slh = Tl["srm_x", "srm_x"]
K_slh = Tl["srm_p", "srm_x"]
γA, γS = siteL.γA, siteL.γS
r_ana = r64(γA, 0, 0, γS, 0, 0, ωgrid)
K_ana = K14(siteL, ωgrid)
K_two = K_ana .* (1 + γA / γS) .* (γS ./ (γS .+ im .* ωgrid)) .^ 2   # exact for the two-mode model
@printf("  max |r_SLHQS - r_Eq64|            = %.2e\n", maximum(abs.(r_slh .- r_ana)))
@printf("  max |H_qp|                        = %.2e (Eq. 44: 0)\n", maximum(abs.(Tl["srm_x", "srm_p"])))
@printf("  max rel |K_SLHQS - K_Eq14|/|K|    = %.2e (10 Hz - 5 kHz)\n", relerr(K_slh, K_ana))
@printf("  max rel ||K_SLHQS| - |K_Eq14||/|K| = %.2e; phase difference at 5 kHz %.2f° (SRC pole, 2 atan(Ω/γS) = %.2f°)\n",
    relerr(abs.(K_slh), abs.(K_ana)), rad2deg(angle(K_slh[end] / K_ana[end])), rad2deg(2atan(ωgrid[end] / γS)))
@printf("  max rel |K_SLHQS - K_two-pole|/|K| = %.2e\n", relerr(K_slh, K_two))
v0 = slh_values(siteL)
@printf("  implied arm power from Ωsql: LLO %.0f kW, LHO %.0f kW (Table I: 200, 190 kW)\n",
    v0.PA / 1e3, slh_values(SITES["LHO"]).PA / 1e3)

# Sign of the readout angle. With K of Eq. (14) (negative at low frequency, as SLHQS gives) and
# v(ζ) = [sin ζ, cos ζ] of Eq. (28), Eq. (45) gives Γ = 1 + cos²ζ|K|² - sin(2ζ)|K|, the opposite
# sign of the middle term of Eq. (46). The paper's statement is physical: ζ = -13° lowers Γ at
# low frequency. ZSIGN maps the paper's ζ to the angle used with SLHQS outputs so that this holds.
const ZSIGN = Ref(1.0)
let i40 = argmin(abs.(fgrid .- 40))
    Γz(ζ) = abs2(sind(ζ) * r_slh[i40] + cosd(ζ) * K_slh[i40]) + abs2(cosd(ζ) * r_slh[i40])
    @printf("  Γ(40 Hz): ζ=0 %.3f, ζ=-13° %.3f, ζ=+13° %.3f\n", Γz(0), Γz(-13), Γz(13))
    ZSIGN[] = Γz(-13) < Γz(0) ? 1.0 : -1.0
    @printf("  ZSIGN = %+.0f\n", ZSIGN[])
end

# Γ and θ for the ideal (lossless, undetuned) interferometer against Eqs. (46)-(47)
for ζ in (0.0, -13.0)
    v = [sind(ζ) cosd(ζ)]
    mq = sind(ζ) .* r_slh .+ cosd(ζ) .* K_slh          # v·H e_q
    mp = cosd(ζ) .* r_slh                               # v·H e_p
    met = mvec_metrics(mq, mp)
    Γ = abs2.(mq) .+ abs2.(mp)
    @printf("  ζ=%5.1f°: max rel |Γ - Eq46(ζ)|/Γ = %.2e, |Γ - Eq46(-ζ)|/Γ = %.2e (K two-pole: %.2e);  max |θ - Eq47(ζ)| = %.2e rad, |θ - Eq47(-ζ)| = %.2e rad (Eq.36 form vs Eq47(ζ): %.2e)\n",
        ζ, relerr(Γ, Γ46(K_ana, ζ)), relerr(Γ, Γ46(K_ana, -ζ)), relerr(Γ, Γ46(K_two, -ζ)),
        maximum(abs.(met.θ .- θ47(K_two, ζ))), maximum(abs.(met.θ .- θ47(K_two, -ζ))), maximum(abs.(met.θ36 .- θ47(K_two, ζ))))
end

# ------------------------------------------------------------------------------------------
section("4. SRC detuning: sign and Eq. (67)")
# θ from detuning alone (no radiation pressure), referenced to 3 kHz, at ζ = 0
function θ_detuned(site, dsign)
    T = transfer_function(subsby(qifo, value_dict(site; rp = false, lossy = false, dsign)), ωgrid)
    mq = T["srm_p", "srm_x"]; mp = T["srm_p", "srm_p"]
    θ = mvec_metrics(mq, mp).θ
    return θ .- θ[i3k]
end
θ67(site, Ω) = 2 .* site.δA .* site.γA ./ (site.γA^2 .+ Ω .^ 2)
i200 = argmin(abs.(fgrid .- 200))
for site in (SITES["LLO"], SITES["LHO"])
    θp = θ_detuned(site, 1.0); θm = θ_detuned(site, -1.0)
    ana = θ67(site, ωgrid) .- θ67(site, ωgrid[i3k])
    @printf("  %s: θ(200 Hz)-θ(3 kHz): dsign=+1 %.2f°, dsign=-1 %.2f°, Eq.67 δA-term %.2f°\n",
        site.name, rad2deg(θp[i200]), rad2deg(θm[i200]), rad2deg(ana[i200]))
end
θp = θ_detuned(siteL, 1.0); θm = θ_detuned(siteL, -1.0)
ana = θ67(siteL, ωgrid) .- θ67(siteL, ωgrid[i3k])
DSIGN[] = sign(θp[i200]) == sign(ana[i200]) ? 1.0 : -1.0
θsel = DSIGN[] > 0 ? θp : θm
@printf("  chosen dsign = %+.0f (Δs = %+.0f rad/s); max |θ_SLHQS - Eq.67| = %.2f° over 10 Hz-5 kHz\n",
    DSIGN[], slh_values(siteL).Δs, rad2deg(maximum(abs.(θsel .- ana))))

# ------------------------------------------------------------------------------------------
section("5. Full model per site")

"Readout noise relative to shot noise: sum over every input quadrature (vacuum) of |v·T|²."
function noise(T, qss, port, ζ)
    return vec(sum(abs2.(readout(T, port, c, ζ)) for c in input_names(qss)))
end

function site_model(site, ζpaper)
    ζ = ZSIGN[] * ζpaper                     # angle applied to the SLHQS output quadratures
    v = slh_values(site)
    ηO = ηO_ASSUMED; ηI = (1 - site.ΛIO) / ηO
    nf = length(ωgrid)
    # bare interferometer: H_R and its loss columns
    Ti = transfer_function(subsby(qifo, value_dict(site)), ωgrid)
    HR = [[Ti["srm_x", "srm_x"][k] Ti["srm_x", "srm_p"][k]; Ti["srm_p", "srm_x"][k] Ti["srm_p", "srm_p"][k]] for k in 1:nf]
    lossc = ["larm_x", "larm_p", "lsrc_x", "lsrc_p"]
    TR = [[Ti[o, c][k] for o in ("srm_x", "srm_p"), c in lossc] for k in 1:nf]
    vv = [sind(ζ) cosd(ζ)]
    Γ1 = [sum(abs2, vv * HR[k]) + sum(abs2, vv * TR[k]) for k in 1:nf]          # Eq. (39)
    # with injection and readout losses: the vector m (Eq. 35)
    To = transfer_function(subsby(qio, value_dict(site)), ωgrid)
    mq = readout(To, "ro_out1", "inj_in1_x", ζ); mp = readout(To, "ro_out1", "inj_in1_p", ζ)
    Nref = noise(To, qio, "ro_out1", ζ)
    sig = abs.(readout(To, "ro_out1", :ifo_tm_p, ζ)) .* (v.μ .* ωgrid .^ 2 .* v.x0 ./ ħ)   # per m of DARM
    m1 = mvec_metrics(mq, mp)
    # two transverse modes (Sec. VI): ψR assumed π, ΥI from Eq. (81)
    ψR = π
    ΥI = solve_ΥI(site.ΥR, site.ΥO, ψR)
    rows = [twomode_row(HR[k], TR[k], ζ, ΥI, 0.0, site.ΥO, ψR, 0.0) for k in 1:nf]
    Γ2 = [sum(abs2, h) + sum(abs2, t) for (h, t) in rows]                          # Eq. (E20)
    # The fitted Λ_IO is taken to include Υ_O: the paper's Fig. 3 loss curves start at Λ_IO
    # (31%, 34%) at low frequency, which Eq. (84) as printed (with Υ_O added) does not give.
    ηI2 = ηI / (1 - site.ΥO)
    mq2 = sqrt(ηI2 * ηO) .* [h[1] for (h, _) in rows]
    mp2 = sqrt(ηI2 * ηO) .* [h[2] for (h, _) in rows]
    Nref2 = ηO .* Γ2 .+ (1 - ηO)
    m2 = mvec_metrics(mq2, mp2)
    return (; site, ζ = ζpaper, ζi = ζ, v, ηI, ηO, HR, TR, Ti, Γ1, mq, mp, Nref, sig, m1, ΥI, Γ2, mq2, mp2, Nref2, m2,
        η1 = m1.ηΓ ./ Γ1, η2 = m2.ηΓ ./ Γ2)
end

Qk(N, Nref, Γ) = (N .- Nref) ./ Γ .+ 1                                            # Eq. (21)

results = Dict{Tuple{String, Float64}, Any}()
for site in (SITES["LLO"], SITES["LHO"]), ζ in site.ζs
    R = timed(() -> site_model(site, ζ), "site model $(site.name) ζ=$(ζ)")
    results[(site.name, ζ)] = R
    @printf("  %s ζ=%5.1f°: ηI=%.3f ηO=%.3f, ΥI=%.4f (ψR=π), Γ(30 Hz)=%.3f, Γ(3 kHz)=%.4f\n",
        site.name, ζ, R.ηI, R.ηO, R.ΥI, R.Γ1[argmin(abs.(fgrid .- 30))], R.Γ1[i3k])
    @printf("     max |Nref_io - (ηO Γ + 1 - ηO)| = %.2e\n", maximum(abs.(R.Nref .- (R.ηO .* R.Γ1 .+ 1 .- R.ηO))))
    @printf("     1-η single-mode: %.3f (100 Hz) %.3f (3 kHz); two-mode: %.3f / %.3f; Eq.84: %.3f / %.3f\n",
        1 - R.η1[argmin(abs.(fgrid .- 100))], 1 - R.η1[i3k], 1 - R.η2[argmin(abs.(fgrid .- 100))], 1 - R.η2[i3k],
        1 - (1 - site.ΛIO) * (1 - 100^2 / (site.γA^2 / (2π)^2 + 100^2) * site.ΥR),
        1 - (1 - site.ΛIO) * (1 - 3000^2 / (site.γA^2 / (2π)^2 + 3000^2) * site.ΥR))
    @printf("     max Ξ: single-mode %.2e, two-mode %.2e\n", maximum(R.m1.Ξ), maximum(R.m2.Ξ))
end

# Verification: the full SLHQS chain (squeezer → … → readout) against the m-vector formula
section("6. Full SLHQS chain against the decomposition N = |m R(φ) S(r)|² + losses")
for site in (SITES["LLO"], SITES["LHO"])
    ζ = site.ζs[1]; R = results[(site.name, ζ)]
    θ3k = R.m1.θ[i3k]
    worst = 0.0; worstapprox = 0.0
    for φk in site.φk[1:4]
        φ = deg2rad(φk) + θ3k
        Tf = transfer_function(subsby(qfull, value_dict(site; φ, ζ)), ωgrid)
        Nf = noise(Tf, qfull, "ro_out1", R.ζi)
        Nm = noise_from_m(R.mq, R.mp, φ, site.e2r, R.Nref)
        worst = max(worst, maximum(abs.(Nf .- Nm) ./ Nm))
        # Eq. (21)/(8) approximation Q ≈ η S + 1 - η with S from θ, Ξ ignored
        S = site.e2r^-1 .* cos.(φ .- R.m1.θ) .^ 2 .+ site.e2r .* sin.(φ .- R.m1.θ) .^ 2
        Qa = R.η1 .* S .+ 1 .- R.η1
        worstapprox = max(worstapprox, maximum(abs.(10log10.(Qk(Nf, R.Nref, R.Γ1)) .- 10log10.(Qa))))
    end
    @printf("  %s: max rel |N_chain - N_m| = %.2e;  max |Q_chain - (ηS+1-η)| = %.3f dB\n", site.name, worst, worstapprox)
end

# ------------------------------------------------------------------------------------------
section("7. Figure 3: Q_k, loss and squeezing angle")
colors = Makie.wong_colors()
cyc(i) = [colors; :black; :gray40; :purple; :brown; :olive][mod1(i, 12)]
fig = Figure(size = (1200, 1050))
for (j, site) in enumerate((SITES["LLO"], SITES["LHO"]))
    ζ = site.ζs[1]; R = results[(site.name, ζ)]
    θ3 = R.m2.θ[i3k]
    ax1 = Axis(fig[1, j]; xscale = log10, title = "Fig. 3$( 'A' + j - 1): $(site.name), model ζ = $(ζ)°",
        ylabel = "Q_k(Ω) [dB]", xticks = [30, 100, 300, 1000, 3000])
    for (i, φk) in enumerate(site.φk)
        φ = deg2rad(φk) + θ3
        N = noise_from_m(R.mq2, R.mp2, φ, site.e2r, R.Nref2)
        lines!(ax1, fgrid, 10log10.(Qk(N, R.Nref2, R.Γ2)); color = cyc(i), label = @sprintf("φ=%.1f°", φk))
    end
    xlims!(ax1, 30, 4000); ylims!(ax1, -5, 9)
    axislegend(ax1; nbanks = 3, position = :rb, labelsize = 9, framevisible = false)
    ax2 = Axis(fig[2, j]; xscale = log10, ylabel = "loss 1-η(Ω) [%]", xticks = [30, 100, 300, 1000, 3000])
    for (ζi, ls) in zip(site.ζs, (:solid, :dash))
        Ri = results[(site.name, ζi)]
        lines!(ax2, fgrid, 100 .* (1 .- Ri.η2); color = :darkorange, linestyle = ls, label = "two-mode model ζ=$(ζi)°")
        lines!(ax2, fgrid, 100 .* (1 .- Ri.η1); color = :gray50, linestyle = ls, label = "single-mode (SLHQS) ζ=$(ζi)°")
    end
    Λ84 = 1 .- (1 - site.ΛIO) .* (1 .- ωgrid .^ 2 ./ (site.γA^2 .+ ωgrid .^ 2) .* site.ΥR)
    lines!(ax2, fgrid, 100 .* Λ84; color = :red, linestyle = :dot, label = "Eq. 84 without Υ_O: Λ_IO=$(Int(100site.ΛIO))%, Υ_R=$(Int(100site.ΥR))%")
    xlims!(ax2, 30, 4000)
    axislegend(ax2; position = :lt, labelsize = 9, framevisible = false)
    ax3 = Axis(fig[3, j]; xscale = log10, ylabel = "θ(Ω) [deg], θ(3 kHz)=0", xlabel = "Frequency [Hz]",
        xticks = [30, 100, 300, 1000, 3000])
    for (ζi, ls) in zip(site.ζs, (:solid, :dash))
        Ri = results[(site.name, ζi)]
        lines!(ax3, fgrid, rad2deg.(Ri.m2.θ .- Ri.m2.θ[i3k]); color = :darkorange, linestyle = ls, label = "model ζ=$(ζi)°")
    end
    xlims!(ax3, 30, 4000); ylims!(ax3, site.name == "LLO" ? (-10, 50) : (-10, 25))
    axislegend(ax3; position = :rt, labelsize = 9, framevisible = false)
end
save(joinpath(FIG, "fig3_Qk_loss_angle.png"), fig)
println("  saved fig3_Qk_loss_angle.png")
for site in (SITES["LLO"], SITES["LHO"])
    for ζi in site.ζs
        R = results[(site.name, ζi)]
        θr = rad2deg.(R.m2.θ .- R.m2.θ[i3k])
        f30 = argmin(abs.(fgrid .- (site.name == "LLO" ? 30 : 40)))
        imin = argmin(θr[f30:end]) + f30 - 1
        @printf("  %s ζ=%5.1f°: θ(%d Hz)=%.1f°, min θ=%.1f° at %.0f Hz; loss %.1f%% (100 Hz) -> %.1f%% (3 kHz)\n",
            site.name, ζi, round(Int, fgrid[f30]), θr[f30], θr[imin], fgrid[imin],
            100(1 - R.η2[argmin(abs.(fgrid .- 100))]), 100(1 - R.η2[i3k]))
    end
end

# ------------------------------------------------------------------------------------------
section("8. Figure 2: displacement noise (quantum part only)")
fig = Figure(size = (1200, 620))
for (j, site) in enumerate((SITES["LLO"], SITES["LHO"]))
    ζ = site.ζs[1]; R = results[(site.name, ζ)]
    ax = Axis(fig[1, j]; xscale = log10, yscale = log10, title = "Fig. 2$('A' + j - 1): $(site.name) quantum noise model",
        xlabel = "Frequency [Hz]", ylabel = "displacement ASD [m/√Hz]", xticks = [30, 100, 300, 1000, 3000],
        yticks = [1e-20, 2e-20, 5e-20, 1e-19, 2e-19])
    shot = 1 ./ R.sig
    lines!(ax, fgrid, shot; color = :darkorange, linewidth = 2, label = "shot noise √G")
    lines!(ax, fgrid, sqrt.(R.Nref2) ./ R.sig; color = :black, label = "quantum, no squeezing")
    θ3 = R.m2.θ[i3k]
    for (i, φk) in enumerate(site.φfig2)
        N = noise_from_m(R.mq2, R.mp2, deg2rad(φk) + θ3, site.e2r, R.Nref2)
        lines!(ax, fgrid, sqrt.(N) ./ R.sig; color = cyc(i), label = @sprintf("φ=%.1f°", φk))
    end
    if site.name == "LLO"
        scatter!(ax, [30.0, 2980.0], [1.87e-20, 1.25e-19]; color = :darkorange, marker = :xcross, markersize = 14,
            label = "paper shot noise (read off)")
        scatter!(ax, [2980.0], [8.8e-20]; color = cyc(1), marker = :xcross, markersize = 14, label = "paper φ=-3.9° data (read off)")
    end
    xlims!(ax, 30, 4000); ylims!(ax, 8e-21, 2.5e-19)
    Legend(fig[2, j], ax; nbanks = 3, labelsize = 10, framevisible = false, tellheight = true, tellwidth = false)
    i30 = argmin(abs.(fgrid .- 30))
    ana = sqrt.(ħ * site.La .* (site.γA^2 .+ ωgrid .^ 2) ./ (4 * site.γA * k0 * R.v.PA * R.ηO))
    @printf("  %s: shot noise SLHQS %.3e (30 Hz), %.3e (2980 Hz); ratio to ideal formula sqrt(ħLa(γ²+Ω²)/(4γkPA ηO)) at 10/30/300/2980 Hz: %s\n",
        site.name, shot[i30], shot[argmin(abs.(fgrid .- 2980))],
        join([@sprintf("%.3f", shot[argmin(abs.(fgrid .- fx))] / ana[argmin(abs.(fgrid .- fx))]) for fx in (10, 30, 300, 2980)], "/"))
    if site.name == "LLO"
        N = noise_from_m(R.mq2, R.mp2, deg2rad(-3.9) + θ3, site.e2r, R.Nref2)
        k = argmin(abs.(fgrid .- 2980))
        @printf("  LLO φ=-3.9° at 2980 Hz: model %.2e m/√Hz (paper data read off ≈ 8.8e-20); ratio to shot %.3f\n",
            sqrt(N[k]) / R.sig[k], sqrt(N[k]))
    end
end
save(joinpath(FIG, "fig2_displacement_noise.png"), fig)
println("  saved fig2_displacement_noise.png")

# ------------------------------------------------------------------------------------------
section("9. Figure 4: two-photon matrix H_R of the interferometer")
fig = Figure(size = (1100, 700))
R = results[("LLO", -13.0)]
Rnd = transfer_function(subsby(qifo, value_dict(siteL; detuned = false, lossy = false)), ωgrid)
labels = [("srm_x", "srm_x", "H_qq (r)"), ("srm_x", "srm_p", "H_qp"), ("srm_p", "srm_x", "H_pq (K r-like)"), ("srm_p", "srm_p", "H_pp (r)")]
for (i, (o, c, lab)) in enumerate(labels)
    ax = Axis(fig[(i - 1) ÷ 2 + 1, (i - 1) % 2 + 1]; xscale = log10, yscale = o == c ? identity : log10, title = "Fig. 4 H_R: " * lab,
        xlabel = "Frequency [Hz]", ylabel = "|entry|")
    o == c && ylims!(ax, 0.98, 1.002)
    lines!(ax, fgrid, abs.(R.Ti[o, c]) .+ 1e-12; color = :black, label = "SLHQS, detuned + lossy")
    lines!(ax, fgrid, abs.(Rnd[o, c]) .+ 1e-12; color = :steelblue, linestyle = :dash, label = "SLHQS, ideal")
    if (o, c) == ("srm_p", "srm_x")
        lines!(ax, fgrid, abs.(K14(siteL, ωgrid)); color = :red, linestyle = :dot, label = "Eq. 14 K(Ω)")
    elseif o == c
        lines!(ax, fgrid, abs.(r64(γA, 0, 0, γS, 0, 0, ωgrid)); color = :red, linestyle = :dot, label = "Eq. 64 r₂(Ω)")
    end
    axislegend(ax; position = :lb, labelsize = 9, framevisible = false)
end
save(joinpath(FIG, "fig4_HR_twophoton.png"), fig)
println("  saved fig4_HR_twophoton.png")

# ------------------------------------------------------------------------------------------
section("10. Breadboard DRFPMI against the SLHQS coupled-cavity reduction")
γAb, γSb = bandwidths(siteL)
@printf("  Eq. 60-61 from mirrors: γA/2π = %.1f Hz, γS/2π = %.0f Hz\n", γAb / 2π, γSb / 2π)
fbb = collect(logrange_(1.0, 30e3, 300))
ωbb = 2π .* fbb
bbsys0 = timed(() -> drfpmi(siteL; φSRC = 0.0), "build_network(DRFPMI) θ_SRC = 0")
r0 = [bbsys0(im * w)[2, 2] for w in 2π .* [0.0, 10.0, 100.0]]
@printf("  θ_SRC = 0 (Breadboard default): r_AS(0, 10, 100 Hz) = %s\n", string(round.(r0, digits = 3)))
# SLHQS with mirror-derived bandwidths, lossless, no radiation pressure
function slh_HR_bb(ωs, Δs)
    vals = value_dict(siteL; rp = false, lossy = false)
    vals["κs"] = 2(γAb + γSb); vals["g"] = sqrt(γAb * γSb); vals["Δs"] = Δs
    T = transfer_function(subsby(qifo, vals), ωs)
    return [[T["srm_x", "srm_x"][k] T["srm_x", "srm_p"][k]; T["srm_p", "srm_x"][k] T["srm_p", "srm_p"][k]] for k in eachindex(ωs)]
end
φdet = k0 * siteL.ΔLs                       # one-way SRC phase from ΔLs
δSdet = -c0 * k0 * siteL.ΔLs / siteL.Ls     # Eq. (63)
fig = Figure(size = (1100, 450))
ax1 = Axis(fig[1, 1]; xscale = log10, xlabel = "Frequency [Hz]", ylabel = "phase of H_qq [deg]", title = "Dark-port reflection, LLO mirrors (no radiation pressure)")
ax2 = Axis(fig[1, 2]; xscale = log10, yscale = log10, xlabel = "Frequency [Hz]", ylabel = "max |H_BB - H_SLHQS|", title = "Breadboard (delays) vs SLHQS (2 modes)")
for (lab, φs, sgnΔ, col) in (("undetuned", 0.0, 0.0, :black), ("ΔLs detuned", φdet, 1.0, :steelblue))
    bbq = drfpmi(siteL; φSRC = π / 2 + φs, field = OpticalField{(2,)}())
    Hb = bb_HR(bbq, ωbb)
    # choose the sign of Δs ↔ φSRC and the overall sign that best match
    best = (Inf, 0.0, 1.0)
    for sΔ in (1.0, -1.0), sg in (1.0, -1.0)
        Hs = slh_HR_bb(ωbb, sΔ * δSdet * (φs == 0 ? 0 : 1))
        e = maximum(maximum(abs.(sg .* Hb[k] .- Hs[k])) for k in eachindex(ωbb) if fbb[k] <= 5000)
        e < best[1] && (best = (e, sΔ, sg))
    end
    Hs = slh_HR_bb(ωbb, best[2] * δSdet * (φs == 0 ? 0 : 1))
    err = [maximum(abs.(best[3] .* Hb[k] .- Hs[k])) for k in eachindex(ωbb)]
    @printf("  %s: overall sign %+.0f, Δs = %+.0f·δS(Eq.63); max |ΔH| ≤5 kHz: %.2e; at 10 kHz %.2e; at 30 kHz %.2e\n",
        lab, best[3], best[2], best[1], err[argmin(abs.(fbb .- 1e4))], err[end])
    lines!(ax1, fbb, rad2deg.(angle.(best[3] .* [h[1, 1] for h in Hb])); color = col, label = "Breadboard $lab")
    lines!(ax1, fbb, rad2deg.(angle.([h[1, 1] for h in Hs])); color = col, linestyle = :dash, label = "SLHQS $lab")
    lines!(ax2, fbb, err .+ 1e-16; color = col, label = lab)
end
axislegend(ax1; position = :lb, labelsize = 9); axislegend(ax2; position = :lt, labelsize = 9)
save(joinpath(FIG, "breadboard_vs_slhqs.png"), fig)
println("  saved breadboard_vs_slhqs.png")
try
    timed(() -> render(FDS, joinpath(FIG, "diagram_breadboard_FDS.png")), "render(FDS)")
catch e
    println("  render(FDS) failed: ", sprint(showerror, e)[1:min(end, 300)])
end

# ------------------------------------------------------------------------------------------
section("11. The same interferometer with the free mass in SI units")
# x in metres and p = momentum/ħ: H = ħ p²/(2μ) - (G/√2) x (a + a†). The A matrix then spans
# 1e-35 … 1e21, and the frequency response is wrong without any warning.
let subs = [OpticalMode("arm"), OpticalMode("src"), MechanicalMode("tm", PhaseSpace)]
    a, = operators(subs, "arm"); b, = operators(subs, "src"); x, p = operators(subs, "tm")
    @variables g κs Gp μ
    H = im * g * (a' * b - b' * a) + ħ * p^2 / (2μ) - Gp * x * (a + a')
    q = QuantumStateSpace(SLH("ifoSI", subs, ["srm"], ["srm"], [1], [sqrt(κs) * b], H))
    pp = Dict(string(k) => k for k in parameters(q))
    v = slh_values(siteL; detuned = false, lossy = false)
    nSI = substitute(q, Dict(pp["g"] => v.g, pp["κs"] => v.κs, pp["Gp"] => v.G / sqrt(2), pp["μ"] => v.μ))
    KSI = transfer_function(nSI, ωgrid)["srm_p", "srm_x"]
    @printf("  cond(A) = %.1e; max rel |K_SI - K_two-pole| = %.2e (scaled coordinates: %.2e)\n",
        cond(Matrix{Float64}(nSI.A)), relerr(KSI, K_two), relerr(K_slh, K_two))
end

println("\ndone")
