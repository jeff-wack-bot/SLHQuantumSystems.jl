# Kerckhoff & Lehnert, "Superconducting Microwave Multivibrator Produced by Coherent Feedback",
# PRL 109, 153602 (2012). Run: julia --project=examples/papers examples/papers/kerckhoff_lehnert_2012/model.jl
#
# 1. The network (supplement Fig. 7) as one SLH with SLHQuantumSystems; print S, L, H.
# 2. Mean-field equations from the network SLH; compare with supplement Eqs. (13) and (14).
# 3. Fig. 2: linear response, SLHQS state space (quasi-static in the probe frequency) and a
#    Breadboard scattering network with real delays.
# 4. Figs. 3, 4, 5c and supplement Fig. 8c: integration of the mean-field equations.
# 5. Supplement Fig. 10: poles of the network linearised about its fixed points, from an SLHQS
#    state space of the linearised SLH, with and without the paper's delay approximation;
#    and a nonlinear delay simulation (delay.jl) of the hypothesis behind Fig. 5a vs 5c.

const DIR = @__DIR__
include(joinpath(DIR, "network.jl"))
include(joinpath(DIR, "meanfield.jl"))
include(joinpath(DIR, "sim.jl"))
include(joinpath(DIR, "delay.jl"))
include(joinpath(DIR, "breadboard_linear.jl"))
using CairoMakie, LinearAlgebra, Printf, DelimitedFiles
const FIG = joinpath(DIR, "figures")
mkpath(FIG)

# Paper parameters, supplement p. 19: κ = 1/√3, Δ = 0.69, χ = -4κ²/(3√3) (normalised),
# phase 2.65 rad per interconnection round trip, 0.4 dB loss per TKC pass.
const φ0 = 2.65
const η0 = 10^(-0.04)
banner(s) = (println("\n", "="^100, "\n", s, "\n", "="^100); flush(stdout))

# ───────────────────────────────────────────────────────────────────────────────────────────
banner("1. Lossless network with π phase shifts (supplement Eqs. 10-13)")
t = @elapsed net0 = multivibrator(lossy = false, φ = π)
@printf("built in %.1f s (with symbolic phases φ, the loop-closing feedbackreduce P1_out => BB_in2 did not finish in 4 min)\n", t)
println("inputs  ", net0.inputs, "   (W0_in = In0, W1_in = In1: vacuum inputs of the drives)")
println("outputs ", net0.outputs, "   (BA_out2 = Out1, BB_out2 = Out0)")
println("S = ", net0.S)
for (j, Lj) in enumerate(net0.L)
    println("L[$j] = ", Lj)
end
println("H = ", net0.H)
rhs0, outs0, u, v = meanfield(net0)
println("\nMean-field equations (z_k = u[k] + i v[k] = ⟨TKC_k a⟩):")
for (k, r) in enumerate(rhs0)
    println("dz$(k-1)/dt = ", r)
end
println("""
Paper Eq. (13): dz0/dt = -(iΔ0 + κ/3) z0 - iχ0 z0* z0² - 2i(√2κ/3) z1 + (√(2κ)/3)(√2 i α0 + α1).
Here (TKC field decay κ, L = -i√(2κ)a): the same, except the α1 term enters as -α1. This
network's S (row Out0 = [2√2i/3, 1/3], the paper's S_N) fixes the α1 coefficient of L to +1/3·(S)
for a drive W1 fed by a series product; the paper's L_N prints -1/3, so Eqs. (12)-(13) disagree
with their own S_N on the sign of α1.""")

# ───────────────────────────────────────────────────────────────────────────────────────────
banner("2. Paper network: phase 2.65 rad, 0.4 dB loss after each TKC (supplement Fig. 7, Eq. 14)")
net = multivibrator(φ = φ0, η = η0, lossafter = true)
println("inputs  ", net.inputs)
println("outputs ", net.outputs)
println("S = "); show(stdout, "text/plain", round.(ComplexF64.(net.S), digits = 4)); println()
for (j, Lj) in enumerate(net.L)
    println("L[$j] = ", Lj)
end
println("H = ", net.H)

function tkc_values(sys; κ = κn, Δ = Δn, χ = χn)
    vals = Dict{Any, Any}()
    for k in ("0", "1")
        vals[param(sys, "TKC$(k)_κ")] = κ
        vals[param(sys, "TKC$(k)_Δ")] = Δ
        χ === nothing || (vals[param(sys, "TKC$(k)_χ")] = χ)
    end
    return vals
end
drv = [(param(net, "W0_αr"), param(net, "W0_αi")), (param(net, "W1_αr"), param(net, "W1_αi"))]
f = numeric_meanfield(net, tkc_values(net), drv)
const IMF = Integrator(f, findfirst(==("BB_out2"), net.outputs), findfirst(==("BA_out2"), net.outputs))

# Coefficients of the mean-field equations, read off numerically (they are polynomials:
# linear in z, α plus the Kerr term), compared with Eq. (14)
paper14 = Dict(
    "dz0: z0" => -0.269835722981436 - 0.944502934755685im, "dz0: z1" => -0.117914147124703 - 0.582406649882899im,
    "dz0: z0*z0²" => 0.256600119639834im, "dz0: α0" => -0.16747234932605 + 0.557479734216854im,
    "dz0: α1" => 0.383245128440802 - 0.0775918723951391im,
    "dz1: z0" => -0.117914147124703 - 0.582406649882899im, "dz1: z1" => -0.269835722981436 - 0.944502934755685im,
    "dz1: α0" => 0.383245128440802 + 0.0775918723951391im, "dz1: α1" => 0.16747234932605 - 0.557479734216854im,
    "Out0: z0" => -0.286174530945919 + 0.236841667739385im, "Out0: z1" => 0.109731478271128 + 0.541990548354401im,
    "Out0: α0" => 0.155850582048067 + 0.895420212859944im, "Out0: α1" => -0.356649778754219 + 0.0722073734777465im,
    "Out1: z0" => 0.109731478271128 + 0.541990548354401im, "Out1: z1" => -0.286174530945919 + 0.236841667739385im,
    "Out1: α0" => -0.356649778754219 - 0.0722073734777465im, "Out1: α1" => 0.155850582048067 - 0.895420212859944im)
function eom_coefficients(I)
    F(z, a) = (r = I.f(z, a); [r[1]; r[2][I.out0]; r[2][I.out1]])   # [dz0, dz1, Out0, Out1]
    Z = zeros(ComplexF64, 2)
    base = F(Z, Z)
    rows = ("dz0", "dz1", "Out0", "Out1")
    c = Dict{String, ComplexF64}()
    for j in 1:2
        e = zeros(ComplexF64, 2); e[j] = 1
        F1 = F(e, Z) - base; F2 = F(2e, Z) - base
        kerr = (F2 - 2F1) / 6                     # F(x e) = x c + x³ k for the Kerr row
        for (i, r) in enumerate(rows)
            c["$r: z$(j-1)"] = F1[i] - kerr[i]
        end
        j == 1 && (c["dz0: z0*z0²"] = kerr[1])
        Fa = F(Z, e) - base
        for (i, r) in enumerate(rows)
            c["$r: α$(j-1)"] = Fa[i]
        end
    end
    return c
end
coef = eom_coefficients(IMF)
println("\nMean-field coefficients vs supplement Eq. (14) (paper's α1 = -α1 here; see README):")
@printf("  %-12s %-24s %-24s %-10s %s\n", "term", "this model", "Eq. (14)", "|diff|", "|diff| with α1 → -α1")
eq14rows = Tuple{String, ComplexF64, ComplexF64, Float64, Float64}[]
for k in sort(collect(keys(paper14)))
    ours = coef[k]
    flip = endswith(k, "α1") ? -ours : ours
    @printf("  %-12s %-24s %-24s %-10.2g %.2g\n", k, string(round(ours, digits = 5)), string(round(paper14[k], digits = 5)),
        abs(ours - paper14[k]), abs(flip - paper14[k]))
    push!(eq14rows, (k, ours, paper14[k], abs(ours - paper14[k]), abs(flip - paper14[k])))
end
open(joinpath(DIR, "eq14_comparison.csv"), "w") do io
    println(io, "term,re_model,im_model,re_paper,im_paper,absdiff,absdiff_alpha1_flipped")
    for (k, o, p, d, df) in eq14rows
        @printf(io, "%s,%.6f,%.6f,%.6f,%.6f,%.3g,%.3g\n", k, real(o), imag(o), real(p), imag(p), d, df)
    end
end

# ───────────────────────────────────────────────────────────────────────────────────────────
banner("3. Fig. 2: linear response (p ≪ 1), SLHQS state space and Breadboard with delays")
# Physical units: time in ns, angular frequency in rad/ns. κ = 2π·15 MHz (field decay).
const κGHz = 2π * 0.015
const fref = 6.39                       # GHz, the probe carrier of the nonlinear figures
const τrt = 1 / 0.385                   # ns, cable round trip: "385 MHz period" (p. 2)
const f0on = 6.408                      # GHz, TKCs co-resonant
const f0off = 7.2                       # GHz, TKCs "far outside the probed region"
fs = collect(range(6.3, 6.5, length = 201))

# Zero-delay SLH (as in the paper's QHDL model) can only carry the cables' phase as a static
# number, so the response at probe frequency f is computed in the frame of f: Δ = 2π(f0 - f) and
# φ(f) = 2.65 + 2π(f - 6.39 GHz)τrt. That is exact for a CW probe in the linear regime.
function slhqs_linear_response(fs)
    T0on = ComplexF64[]; T1on = ComplexF64[]; T0off = ComplexF64[]; T1off = ComplexF64[]
    tbuild = 0.0
    for fp in fs
        tbuild += @elapsed begin
            lin = multivibrator(kerr = false, drives = false, φ = φ0 + 2π * (fp - fref) * τrt, η = η0, lossafter = true)
            qss = QuantumStateSpace(lin)
        end
        for (f0, T0, T1) in ((f0on, T0on, T1on), (f0off, T0off, T1off))
            num = substitute(qss, tkc_values(lin; κ = κGHz, Δ = 2π * (f0 - fp), χ = nothing))
            T = transfer_function(num, [0.0])
            # complex amplitude gain from the quadrature block: T = G[out_x, in_x] + i G[out_p, in_x]
            push!(T0, T["BB_out2_x", "BA_in1_x"][1] + im * T["BB_out2_p", "BA_in1_x"][1])
            push!(T1, T["BA_out2_x", "BA_in1_x"][1] + im * T["BA_out2_p", "BA_in1_x"][1])
        end
    end
    @printf("SLHQS: %d network builds + QuantumStateSpace, %.1f s\n", length(fs), tbuild)
    return T0on, T1on, T0off, T1off
end
S0on, S1on, S0off, S1off = slhqs_linear_response(fs)

lin = multivibrator(kerr = false, drives = false, φ = φ0, η = η0, lossafter = true)
qss = QuantumStateSpace(lin)
println("Linear network at 6.39 GHz, quadrature basis: states ", state_names(qss))
println("inputs ", input_names(qss))
println("outputs ", output_names(qss))
numqss = substitute(qss, tkc_values(lin; κ = κGHz, Δ = 2π * (f0on - fref), χ = nothing))
println("A [rad/ns] ="); show(stdout, "text/plain", round.(numqss.A, digits = 4)); println()
println("eigenvalues of A [rad/ns]: ", round.(eigvals(numqss.A), digits = 4))

# The same network in the zero-delay picture at fixed φ = 2.65, read as a function of the
# sideband frequency ω = 2π(f - 6.39 GHz) in the annihilation-creation basis.
qac = QuantumStateSpace(lin, AnnihilationCreationBasis())
numac = substitute(qac, tkc_values(lin; κ = κGHz, Δ = 2π * (f0on - fref), χ = nothing))
Tac = transfer_function(numac, 2π .* (fs .- fref))
Tacm = transfer_function(numac, -2π .* (fs .- fref))
Z0 = Tac["BB_out2_a", "BA_in1_a"]; Z0m = Tacm["BB_out2_a", "BA_in1_a"]
iZ = argmax(abs.(Z0)); iZm = argmax(abs.(Z0m))
@printf("zero-delay, fixed φ: |Out0/In1| peaks at ω/2π = %+.4f GHz (s = +iω), %+.4f GHz (s = -iω); co-resonant TKCs are at %+.4f GHz\n",
    fs[iZ] - fref, fs[iZm] - fref, f0on - fref)

# Breadboard: the same network with 25 cm delay lines (τrt round trip per cable), one-sided
# cavities for the TKCs. Breadboard's sideband convention is the conjugate of SLHQS's, which
# maps the round-trip phase φ of a cable to ψ = π/2 - φ (README, Verification).
function bb_response(fs, f0; fsr = FSR_TKC)
    sys = bb_multivibrator(κ = κGHz, f0 = f0, fref = fref, τrt = τrt, ψ = π / 2 - φ0, η = η0, fsr = fsr)
    G = freqresp(sys, 2π .* (fs .- fref))
    iin1 = findfirst(==(:IN1), sys.u)
    return G[findfirst(==(:IN1), sys.y), iin1, :], G[findfirst(==(:IN0), sys.y), iin1, :]  # Out0, Out1
end
# (setting the attenuators' r = 0 logs a warning per build, Breadboard declare.jl:350; silenced)
t = @elapsed Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
    global B0on, B1on = bb_response(fs, f0on); global B0off, B1off = bb_response(fs, f0off)
    global B0onW, B1onW = bb_response(fs, f0on; fsr = 2000.0)
end
@printf("Breadboard: 3 builds + freqresp in %.1f s\n", t)
dB(x) = 20log10(abs(x))
res(a, b) = maximum(abs.(abs.(a) .- abs.(b)))
@printf("max | |T_SLHQS| - |T_Breadboard| |  (amplitude): Out0 on %.2e, Out1 on %.2e, Out0 off %.2e, Out1 off %.2e (12.8 GHz FSR cavities)\n",
    res(S0on, B0on), res(S1on, B1on), res(S0off, B0off), res(S1off, B1off))
@printf("                                     with 2 THz FSR cavities: Out0 on %.2e, Out1 on %.2e\n", res(S0on, B0onW), res(S1on, B1onW))
@printf("phase: max |arg T_SLHQS + arg T_Breadboard + const| (conjugate convention), Out0 on: %.2e rad\n",
    let d = angle.(S0on .* B0onW); maximum(abs.(angle.(cis.(d .- d[1])))) end)

# Out1 dips without TKCs (paper Fig. 2d: about 6.31 and 6.50 GHz)
dips = [fs[i] for i in 2:length(fs)-1 if abs(S1off[i]) < abs(S1off[i-1]) && abs(S1off[i]) < abs(S1off[i+1])]
println("Out1 minima without TKCs [GHz]: ", round.(dips, digits = 4))

let fig = Figure(size = (1100, 700))
    for (col, (Son, Soff, Bon, Boff, nm, coff, con)) in enumerate((
            (S0on, S0off, B0on, B0off, "Out0", :purple, :goldenrod), (S1on, S1off, B1on, B1off, "Out1", :red, :cyan3)))
        axm = Axis(fig[1, col], title = "Fig. 2$(col == 1 ? 'c' : 'd') (theory): linear $nm response, In1 driven",
            ylabel = "Mag. (dB)", limits = (6.3, 6.5, -22, 2))
        axp = Axis(fig[2, col], xlabel = "Frequency (GHz)", ylabel = "Angle (rad)", limits = (6.3, 6.5, -π, π))
        lines!(axm, fs, dB.(Soff), color = coff, label = "without TKCs (SLHQS)")
        lines!(axm, fs, dB.(Son), color = con, label = "with TKCs (SLHQS)")
        scatter!(axm, fs[1:8:end], dB.(Boff[1:8:end]), color = coff, marker = :circle, markersize = 6, label = "Breadboard, delays")
        scatter!(axm, fs[1:8:end], dB.(Bon[1:8:end]), color = con, marker = :circle, markersize = 6)
        lines!(axp, fs, angle.(Soff), color = coff); lines!(axp, fs, angle.(Son), color = con)
        scatter!(axp, fs[1:8:end], -angle.(Bon[1:8:end] .* cis(-angle(Son[1] * Bon[1]))), color = con, markersize = 6)
        for ax in (axm, axp)
            vlines!(ax, [f0on], color = :black, linestyle = :dot)
        end
        col == 2 && axislegend(axm, position = :rb, labelsize = 10)
    end
    Label(fig[0, :], "Kerckhoff & Lehnert Fig. 2c-d: 0.4 dB round-trip loss, 2.65 rad at 6.39 GHz, 385 MHz cable period. Breadboard phases conjugated and offset to the SLHQS reference.", fontsize = 11)
    save(joinpath(FIG, "fig2_linear_response.png"), fig)
end
Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
    render(Multivibrator, joinpath(FIG, "breadboard_diagram.png"))
end

# Sign convention of transfer_function(sys, ω): a single TKC (κ = 0.1, Δ = +1, H = Δa†a), response
# of the mode a to the input a, annihilation-creation basis
let one = tkc("one"; kerr = false), q = QuantumStateSpace(one, AnnihilationCreationBasis())
    nq = substitute(q, Dict(param(one, "κ") => 0.1, param(one, "Δ") => 1.0))
    ωs = collect(-2:0.01:2)
    T = transfer_function(nq, ωs)
    @printf("single TKC, Δ = +1: |a/a_in| peaks at ω = %+.2f (transfer_function evaluates s = iω)\n", ωs[argmax(abs.(T[:a, "in_a"]))])
end

# ───────────────────────────────────────────────────────────────────────────────────────────
banner("4. Bistability and latch (Figs. 3, 4): mean-field integration")
# Drives: α0 = √p0, α1 = -√p1 here (the paper's α1 = -α1 here, so these are in phase in the
# paper's convention). Which relative phase is bistable at the hold point:
for (s, nm) in ((1, "α1 = +√p1"), (-1, "α1 = -√p1"), (im, "α1 = +i√p1"), (-im, "α1 = -i√p1"))
    zs, = settle(IMF, [sqrt(3.2), s * sqrt(1.6)], zeros(ComplexF64, 2))
    zr, = settle(IMF, [sqrt(1.6), s * sqrt(3.2)], zeros(ComplexF64, 2))
    _, a0, a1 = settle(IMF, [sqrt(1.6), s * sqrt(1.6)], zs)
    _, b0, b1 = settle(IMF, [sqrt(1.6), s * sqrt(1.6)], zr)
    @printf("  %-11s hold after set (Out0, Out1) = (%.3f, %.3f), hold after reset = (%.3f, %.3f)\n", nm, a0, a1, b0, b1)
end
const SGN1 = -1.0

movavg(x, w) = [sum(x[max(1, i - w):min(end, i + w)]) / (min(length(x), i + w) - max(1, i - w) + 1) for i in eachindex(x)]

# One adiabatic sweep of the input `which` (0 or 1) from 0 → pmax → 0 with the other input at
# `pother`; Out0 power averaged over 100 time units (≈ 10 periods of the astable oscillation).
function sweep(which, pother; pmax = 3.3, Tsw = 12000.0, dt = 0.5, ripple = false)
    pfun(t) = t < Tsw ? pmax * t / Tsw : pmax * (2 - t / Tsw)
    αfun(t) = which == 0 ? [sqrt(max(pfun(t), 0.0)), SGN1 * sqrt(pother)] : [sqrt(pother), SGN1 * sqrt(max(pfun(t), 0.0))]
    z0, = settle(IMF, αfun(0.0), zeros(ComplexF64, 2))
    ts, _, P0, P1 = run(IMF, αfun, (0.0, 2Tsw); z0, saveat = 0:dt:2Tsw, reltol = 1e-6, abstol = 1e-8)
    P0a = movavg(P0, round(Int, 50 / dt))
    up = ts .<= Tsw
    w = round(Int, 50 / dt)
    R = [maximum(P0[max(1, i - w):min(end, i + w)]) - minimum(P0[max(1, i - w):min(end, i + w)]) for i in eachindex(P0)]
    ripple && return pfun.(ts[up]), P0a[up], pfun.(ts[.!up]), P0a[.!up], R[up]
    return pfun.(ts[up]), P0a[up], pfun.(ts[.!up]), P0a[.!up]
end
others = collect(0.25:0.25:3.0)
t = @elapsed begin
    sw0 = [sweep(0, q) for q in others]          # sweep In0, In1 fixed
    sw1 = [sweep(1, q) for q in others]          # sweep In1, In0 fixed
end
@printf("%d sweeps in %.1f s\n", 2length(others), t)

# Bistable region: up and down sweeps differ by more than 0.1 Pc
function hysteresis_span(sw)
    pu, Pu, pd, Pd = sw
    grid = 0.05:0.01:3.25
    iu(p) = Pu[argmin(abs.(pu .- p))]; id(p) = Pd[argmin(abs.(pd .- p))]
    bi = [p for p in grid if abs(iu(p) - id(p)) > 0.1]
    return isempty(bi) ? (NaN, NaN) : (minimum(bi), maximum(bi))
end
println("Bistable ranges of In0 at fixed In1 (Pc):")
for (q, sw) in zip(others, sw0)
    lo, hi = hysteresis_span(sw)
    @printf("  In1 = %.2f: In0 ∈ [%.2f, %.2f]\n", q, lo, hi)
end

let fig = Figure(size = (1200, 1000))
    cmap = cgrad(:viridis)
    for (k, (sws, xl, ol)) in enumerate(((sw0, "In0 (Pc)", "In1"), (sw1, "In1 (Pc)", "In0")))
        ax = Axis(fig[1, k], title = "Fig. 3$(k == 1 ? 'a' : 'b') (simulated): Out0 power, sweeping $(xl[1:3]) up (solid) and down (dashed)",
            xlabel = xl, ylabel = "Out0 (Pc)", titlesize = 12)
        for (q, (pu, Pu, pd, Pd)) in zip(others, sws)
            c = cmap[(q - 0.25) / 2.75]
            lines!(ax, pu, Pu, color = c); lines!(ax, pd, Pd, color = c, linestyle = :dash)
        end
        Colorbar(fig[1, k][1, 2], colormap = cmap, limits = (0.25, 3.0), label = "$ol (Pc), fixed")
    end
    # Fig. 3d: Out0 power over the (In0, In1) plane from In0 up-sweeps and down-sweeps at
    # In1 = 0, 0.1, …, 3.3; white contour: the two differ by > 0.1 Pc (bistable); black contour:
    # peak-to-peak ripple > 0.1 Pc (astable). The white contour also uses In1 sweeps at fixed In0.
    grid0 = collect(0.0:0.02:3.3)
    q3 = collect(0.0:0.1:3.3)
    ups = zeros(length(grid0), length(q3)); dns = similar(ups); rip = similar(ups)
    for (j, q) in enumerate(q3)
        pu, Pu, pd, Pd, Ru = sweep(0, q; ripple = true)
        for (i, p) in enumerate(grid0)
            iu = argmin(abs.(pu .- p)); id = argmin(abs.(pd .- p))
            ups[i, j] = Pu[iu]; dns[i, j] = Pd[id]; rip[i, j] = Ru[iu]
        end
    end
    # The sweeps only see bistability where both edges lie below 3.3 Pc. The white contour uses a
    # set/reset test instead: at each (p0, p1), start from the state after a set (In0 → 2p0 + 0.5)
    # and after a reset (In1 → 2p1 + 0.5), return to (p0, p1), and compare mean Out0 over 100 units.
    meanP0(α, z0) = (r = run(IMF, _ -> α, (0.0, 500.0); z0, saveat = 400.0:0.5:500.0); (sum(r[3]) / length(r[3]), r[2][end]))
    qq = collect(0.0:0.1:3.3)
    diff1 = zeros(length(qq), length(qq))
    for (i, p0) in enumerate(qq), (j, p1) in enumerate(qq)
        a(x, y) = [sqrt(x), SGN1 * sqrt(y)]
        _, zs = meanP0(a(2p0 + 0.5, p1), zeros(ComplexF64, 2)); _, zr = meanP0(a(p0, 2p1 + 0.5), zeros(ComplexF64, 2))
        ms, = meanP0(a(p0, p1), zs); mr, = meanP0(a(p0, p1), zr)
        diff1[i, j] = abs(ms - mr)
    end
    global bistable_map = diff1
    j16 = argmin(abs.(q3 .- 1.6))
    bi16 = qq[bistable_map[:, argmin(abs.(qq .- 1.6))] .> 0.1]
    @printf("Fig. 3d: at In1 = 1.6 the bistable range of In0 is %.2f-%.2f Pc (hold point In0 = 1.6)\n", extrema(bi16)...)
    for (k, (M, ttl)) in enumerate(((ups, "Fig. 3d (simulated): Out0, In0 swept up"), (dns, "Out0, In0 swept down")))
        ax = Axis(fig[2, k], title = ttl, xlabel = "In0 (Pc)", ylabel = "In1 (Pc)", aspect = DataAspect(), titlesize = 12)
        heatmap!(ax, grid0, q3, M, colormap = :jet, colorrange = (0, 5))
        contour!(ax, qq, qq, bistable_map, levels = [0.1], color = :white, linewidth = 2)
        contour!(ax, grid0, q3, rip, levels = [0.1], color = :black, linewidth = 1.5, linestyle = :dash)
        scatter!(ax, [1.6], [1.6], color = :brown, markersize = 14)
    end
    Colorbar(fig[2, 3], colormap = :jet, limits = (0, 5), label = "Out0 (Pc)")
    save(joinpath(FIG, "fig3_bistability.png"), fig)
end

# Fig. 4: set (In0 doubled), hold (both 1.6 Pc), reset (In1 doubled). The schedule follows
# Fig. 4b; 1 ms of the figure is mapped to 2000 time units (≈ 12 μs), still ≫ the ~50 ns response.
sched = [(0.0, 0.5, "S"), (0.5, 1.0, "H"), (1.0, 1.1, "R"), (1.1, 1.2, "H"), (1.2, 1.3, "R"),
    (1.3, 1.5, "H"), (1.5, 2.0, "S"), (2.0, 2.5, "H")]
const MS = 2000.0
function latch_inputs(tms)
    st = sched[something(findlast(s -> s[1] <= tms, sched), 1)][3]
    return st == "S" ? (3.2, 1.6) : st == "R" ? (1.6, 3.2) : (1.6, 1.6)
end
smooth(t) = (tms = t / MS; p = latch_inputs(tms); p)   # step changes; the ODE solver resolves them
ts4, _, P04, P14 = run(IMF, t -> (p = smooth(t); [sqrt(p[1]), SGN1 * sqrt(p[2])]), (0.0, 2.5MS); saveat = 0:2.0:2.5MS,
    reltol = 1e-7, abstol = 1e-9)
println("Latch: mean (Out0, Out1) over the last 40% of each segment, and peak-to-peak ripple of Out1:")
for (a, b, st) in sched
    i = (ts4 ./ MS .> a + 0.6(b - a)) .& (ts4 ./ MS .< b)
    @printf("  %s  %.2f-%.2f ms: (%.3f, %.3f)  ripple %.2f\n", st, a, b, sum(P04[i]) / count(i), sum(P14[i]) / count(i),
        maximum(P14[i]) - minimum(P14[i]))
end
let fig = Figure(size = (900, 600))
    ax1 = Axis(fig[1, 1], title = "Fig. 4b (simulated): input power", ylabel = "Mag. (Pc)", limits = (0, 2.5, 0, 4))
    pin = [latch_inputs(x) for x in ts4 ./ MS]
    lines!(ax1, ts4 ./ MS, first.(pin), color = :black, label = "In0")
    lines!(ax1, ts4 ./ MS, last.(pin), color = :blue, linestyle = :dash, label = "In1")
    for (a, b, st) in sched
        text!(ax1, (a + b) / 2, 0.5, text = st, align = (:center, :center),
            color = st == "S" ? :blue : st == "R" ? :red : :green)
    end
    axislegend(ax1, position = :rt)
    ax2 = Axis(fig[2, 1], title = "output power", xlabel = "Time (ms, schedule of Fig. 4b; dynamics settle in < 0.1 μs)",
        ylabel = "Mag. (Pc)", limits = (0, 2.5, 0, 5))
    lines!(ax2, ts4 ./ MS, P04, color = (:green, 0.25))
    lines!(ax2, ts4 ./ MS, P14, color = (:magenta, 0.25))
    lines!(ax2, ts4 ./ MS, movavg(P04, 20), color = :green, label = "Out0 (0.5 μs average ≈ 2 MHz bandwidth)")
    lines!(ax2, ts4 ./ MS, movavg(P14, 20), color = :magenta, label = "Out1 (0.5 μs average ≈ 2 MHz bandwidth)")
    axislegend(ax2, position = :rt)
    save(joinpath(FIG, "fig4_latch.png"), fig)
end

# ───────────────────────────────────────────────────────────────────────────────────────────
banner("5. Astable oscillation (Fig. 5c, supplement Fig. 8c), In0 driven alone")
# One normalised time unit is 1/U = 6.13 ns; an angular frequency ω (normalised) is ω·U/2π Hz.
toMHz(ω) = ω * U / 2π / 1e6
fMHz = collect(0.25:0.25:50.0)
function spectrum(ts, P, fMHz)
    x = P .- sum(P) / length(P)
    n = length(x)
    w = [0.5 - 0.5cos(2π * (k - 1) / (n - 1)) for k in 1:n]
    tphys = ts ./ U                         # s
    return [abs2(sum(w .* x .* cis.(-2π * fm * 1e6 .* tphys))) for fm in fMHz]
end
pdBs = collect(-2.0:0.1:5.0)
function astable_scan(runner)
    S = zeros(length(fMHz), length(pdBs)); peak = zeros(length(pdBs)); amp = zeros(length(pdBs))
    for (j, pdB) in enumerate(pdBs)
        ts, P0 = runner(10^(pdB / 10))
        S[:, j] = spectrum(ts, P0, fMHz)
        amp[j] = maximum(P0) - minimum(P0)
        peak[j] = fMHz[argmax(S[:, j])]
    end
    return S, peak, amp
end
mf_runner(p) = (r = run(IMF, _ -> [sqrt(p), 0.0im], (0.0, 3000.0); saveat = 1000.0:0.25:3000.0); (r[1], r[3]))
t = @elapsed S5, peak5, amp5 = astable_scan(mf_runner)
@printf("SLH mean-field scan, %d powers: %.1f s\n", length(pdBs), t)
onset(amp) = (j = findfirst(>(1e-3), amp); isnothing(j) ? NaN : pdBs[j])
j5 = findfirst(>(1e-3), amp5)
@printf("oscillation onset (zero delay): %.1f dB, fundamental %.1f MHz at onset, %.1f MHz at 5 dB (paper Fig. 5c: 1.2 dB, 17 MHz)\n",
    onset(amp5), peak5[j5], peak5[end])

# Independent check of the SLH mean field: the hand-written network equations of delay.jl at
# τ = 0 (algebraic loop solved directly) and at small τ.
let p = 10^(2.58 / 10)
    ts, _, P0, P1 = run(IMF, _ -> [sqrt(p), 0.0im], (0.0, 400.0); saveat = 0:0.01:400.0)
    td, Q0, Q1 = delay_run(κ = κn, Δ = Δn, χ = χn, φ = φ0, η = η0, τ = 0.0, α = (sqrt(p), 0.0im), T = 400.0, h = 0.01)
    @printf("SLH mean field vs hand-written network equations (τ = 0), 2.58 dB, t ≤ 400: max |ΔP0| = %.2e, max |ΔP1| = %.2e (Pc)\n",
        maximum(abs.(P0 .- Q0)), maximum(abs.(P1 .- Q1)))
    p = 10^(0.0 / 10)
    _, _, P0s = run(IMF, _ -> [sqrt(p), 0.0im], (0.0, 400.0); saveat = [400.0])
    _, Q0s = delay_run(κ = κn, Δ = Δn, χ = χn, φ = φ0, η = η0, τ = 0.05, α = (sqrt(p), 0.0im), T = 400.0, h = 0.005)
    @printf("steady Out0 at 0 dB: SLH %.6f, delay equations τ = 0.05 %.6f\n", P0s[end], Q0s[end])
end

# Supplement Fig. 8c: powers in time at 2.58 dB from the undriven state
let p = 10^(2.58 / 10)
    ts, z, P0, P1 = run(IMF, _ -> [sqrt(p), 0.0im], (0.0, 0.25e-6 * U); saveat = 0:0.02:0.25e-6 * U)
    g = sqrt(η0) * cis(φ0); c = sqrt(2κn)
    # TKC0 incident power |d0|², TKC1 incident (= Out1 up to the hybrid split), TKC1 emitted
    # signal, Out0; d_k from the network SLH: d0 = (α0 + i g r1)/√2 with r = -d - i c a
    s = 1 / sqrt(2); k = -im * g * s
    pin0 = Float64[]; pin1 = Float64[]; pe1 = Float64[]
    for zz in z
        b0 = s * (sqrt(p) + g * c * zz[2]); b1 = s * (0 + g * c * zz[1])
        d0 = (b0 + k * b1) / (1 - k^2); d1 = (b1 + k * b0) / (1 - k^2)
        push!(pin0, abs2(d0)); push!(pin1, abs2(d1)); push!(pe1, abs2(g * (-d1 - im * c * zz[2])))
    end
    fig = Figure(size = (700, 420))
    ax = Axis(fig[1, 1], title = "Supplement Fig. 8c (simulated): astable signal powers, In0 = 2.58 dB, CW",
        xlabel = "Time (μs)", ylabel = "Power (Pc)", limits = (0, 0.25, 0, 2.5))
    tμ = ts ./ U .* 1e6
    lines!(ax, tμ, pin0, color = :red, label = "incident on TKC0")
    lines!(ax, tμ, pin1, color = :green, label = "incident on TKC1")
    lines!(ax, tμ, pe1, color = :purple, label = "emitted by TKC1")
    lines!(ax, tμ, P0, color = :blue, label = "Out0")
    axislegend(ax, position = :rt, labelsize = 10)
    save(joinpath(FIG, "figS8c_astable_traces.png"), fig)
    i = tμ .> 0.1
    @printf("Fig. 8c: Out0 power range after 0.1 μs: %.2f-%.2f Pc; TKC0 incident %.2f-%.2f Pc\n",
        minimum(P0[i]), maximum(P0[i]), minimum(pin0[i]), maximum(pin0[i]))
end

# The paper's hypothesis for 5a vs 5c: the cables' delay. delay.jl with τ = τrt (2.6 ns) between TKCs.
const τn = τrt * 1e-9 * U
dl_runner(p) = (r = delay_run(κ = κn, Δ = Δn, χ = χn, φ = φ0, η = η0, τ = τn, α = (sqrt(p), 0.0im), T = 3000.0, h = τn / 40,
    tsave = 1000.0); (r[1][1:25:end], r[2][1:25:end]))
t = @elapsed S5d, peak5d, amp5d = astable_scan(dl_runner)
let p = 10^(2.58 / 10), fr = Float64[]
    for h in (τn / 40, τn / 80)
        r = delay_run(κ = κn, Δ = Δn, χ = χn, φ = φ0, η = η0, τ = τn, α = (sqrt(p), 0.0im), T = 3000.0, h = h, tsave = 1000.0)
        st = max(1, round(Int, 0.25 / h))
        push!(fr, fMHz[argmax(spectrum(r[1][1:st:end], r[2][1:st:end], fMHz))])
    end
    @printf("delay equations step check at 2.58 dB: fundamental %.2f MHz (h = τ/40), %.2f MHz (h = τ/80)\n", fr...)
end
j5d = findfirst(>(1e-3), amp5d)
@printf("delay equations, τ = %.3f units (%.2f ns), %d powers: %.1f s\n", τn, τrt, length(pdBs), t)
@printf("oscillation onset with delay: %.1f dB, fundamental %.1f MHz at onset, %.1f MHz at 2.58 dB (data Fig. 5a: ≈ -1 dB, ≈ 10 MHz)\n",
    onset(amp5d), isnothing(j5d) ? NaN : peak5d[j5d], peak5d[argmin(abs.(pdBs .- 2.58))])

let fig = Figure(size = (1100, 450))
    for (k, (S, ttl)) in enumerate(((S5, "Fig. 5c (simulated): Out0 power spectrum, zero delay (SLH mean field)"),
            (S5d, "Same with 2.6 ns TKC-to-TKC delay (delay.jl; not in the paper)")))
        ax = Axis(fig[1, k], title = ttl, xlabel = "(Input power)/Pc [dB]", ylabel = "Frequency [MHz]", titlesize = 11)
        L = log10.(S' .+ 1e-12 * maximum(S))
        heatmap!(ax, pdBs, fMHz, L, colormap = Reverse(:deep), colorrange = (maximum(L) - 5, maximum(L)))
        k == 1 && scatter!(ax, [1.2], [17.0], color = :transparent, strokecolor = :red, strokewidth = 2, markersize = 20)
        k == 2 && scatter!(ax, [-1.6], [11.0], color = :transparent, strokecolor = :blue, strokewidth = 2, markersize = 20)
    end
    save(joinpath(FIG, "fig5c_spectrum.png"), fig)
end

# ───────────────────────────────────────────────────────────────────────────────────────────
banner("6. Supplement Fig. 10: poles of the linearised network (SLHQS state space of the linearised SLH)")
# Fixed points by Newton iteration on the mean-field equations (continuation in power)
function F!(r, x, α)
    z = [complex(x[1], x[3]), complex(x[2], x[4])]
    dz, _ = IMF.f(z, α)
    r .= [real(dz[1]), real(dz[2]), imag(dz[1]), imag(dz[2])]
end
function jac(x, α; h = 1e-7)
    J = zeros(4, 4); r0 = zeros(4); r = zeros(4)
    F!(r0, x, α)
    for j in 1:4
        xp = copy(x); xp[j] += h
        F!(r, xp, α); J[:, j] = (r - r0) / h
    end
    return J, r0
end
function fixedpoint(x, α)
    for _ in 1:50
        J, r = jac(x, α)
        dx = J \ r
        x = x - dx
        norm(dx) < 1e-12 && break
    end
    return x
end
linnet = multivibrator(linearized = true, drives = false, φ = φ0, η = η0, lossafter = true)
t = @elapsed linqss = QuantumStateSpace(linnet)
@printf("linearised network: QuantumStateSpace in %.1f s; states %s\n", t, string(state_names(linqss)))
println("parameters: ", parameters(linqss))
pdB10 = collect(-2.0:0.25:5.0)
poles_slh = Vector{Vector{ComplexF64}}(); poles_jac = Vector{Vector{ComplexF64}}(); poles_del = Vector{Vector{ComplexF64}}()
x = let z0 = settle(IMF, [10^(-0.2) |> sqrt, 0.0im], zeros(ComplexF64, 2))[1]; [real(z0); imag(z0)] end
# characteristic function with the paper's delay approximation (Fig. 9): e^{-sτ} on the blocks
# by which one TKC drives the other
chardet(s, A, τ) = det(s * I - [A[1:2, 1:2] A[1:2, 3:4] * exp(-s * τ); A[3:4, 1:2] * exp(-s * τ) A[3:4, 3:4]])
function track(λ, A, τ; steps = 40)
    for k in 1:steps
        τk = τ * k / steps
        for _ in 1:30
            h = 1e-7 * (1 + abs(λ))
            d = (chardet(λ + h, A, τk) - chardet(λ - h, A, τk)) / 2h
            δ = chardet(λ, A, τk) / d
            λ -= δ
            abs(δ) < 1e-12 && break
        end
    end
    return λ
end
maxres = 0.0
for pdB in pdB10
    α = [sqrt(10^(pdB / 10)), 0.0im]
    global x = fixedpoint(x, α)
    vals = tkc_values(linnet)
    vals[param(linnet, "TKC0_ar")] = x[1] / 1; vals[param(linnet, "TKC0_ai")] = x[3]
    vals[param(linnet, "TKC1_ar")] = x[2]; vals[param(linnet, "TKC1_ai")] = x[4]
    A = substitute(linqss, vals).A
    λs = sort(eigvals(A), by = λ -> (imag(λ), real(λ)))
    λj = sort(eigvals(jac(x, α)[1]), by = λ -> (imag(λ), real(λ)))
    global maxres = max(maxres, maximum(abs.(λs .- λj)))
    push!(poles_slh, λs); push!(poles_jac, λj)
    push!(poles_del, [track(λ, A, τn) for λ in λs])
end
@printf("max |eig(A_SLHQS) - eig(Jacobian of mean field)| over %d powers: %.2e (normalised units)\n", length(pdB10), maxres)
function crossing(P)
    for j in 2:length(pdB10)
        a = maximum(real.(P[j - 1])); b = maximum(real.(P[j]))
        if a < 0 <= b
            fr = -a / (b - a)
            λ = P[j][argmax(real.(P[j]))]
            return pdB10[j - 1] + fr * (pdB10[j] - pdB10[j - 1]), abs(toMHz(imag(λ)))
        end
    end
    return NaN, NaN
end
c0 = crossing(poles_slh); cd = crossing(poles_del)
@printf("Hopf crossing, no delay: %.2f dB at ±%.1f MHz (paper: 1.2 dB, 17 MHz)\n", c0...)
@printf("Hopf crossing, paper's delay approximation (τ = %.2f ns): %.2f dB at ±%.1f MHz (paper: -1.6 dB, 11 MHz)\n", τrt, cd...)
let fig = Figure(size = (1000, 450))
    for (k, (P, ttl)) in enumerate(((poles_slh, "Fig. S10 left (simulated): poles without delays"),
            (poles_del, "Fig. S10 right: poles with $(round(τrt, digits = 2)) ns cross-delay")))
        ax = Axis(fig[1, k], title = ttl, xlabel = "Real axis [2π MHz]", ylabel = "Imaginary axis [2π MHz]",
            limits = (-20, 12, -25, 25))
        for (j, λs) in enumerate(P)
            scatter!(ax, toMHz.(real.(λs)), toMHz.(imag.(λs)), color = fill(pdB10[j], 4), colormap = :jet,
                colorrange = (-2, 5), marker = :xcross, markersize = 8)
        end
        vlines!(ax, [0], color = :black, linestyle = :dot); hlines!(ax, [0], color = :black, linestyle = :dot)
    end
    Colorbar(fig[1, 3], colormap = :jet, limits = (-2, 5), label = "Input power [dB]")
    save(joinpath(FIG, "figS10_poles.png"), fig)
end
println("\ndone")
