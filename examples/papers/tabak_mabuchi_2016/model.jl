# Tabak & Mabuchi, "Trapped modes in linear quantum stochastic networks with delays",
# EPJ Quantum Technology 3, 3 (2016); arXiv:1510.08942.
#
# Run: julia --project=examples/papers examples/papers/tabak_mabuchi_2016/model.jl
#
# Breadboard holds the delay networks (M1..M4, delays; exact transfer function, Padé).
# potapov.jl finds the poles and the Potapov factors (plain Julia).
# bridge.jl turns the factors into an SLHQuantumSystems SLH (one Fock mode per pole),
# whose QuantumStateSpace gives the ABCD model, transfer functions and time response.

using LinearAlgebra, Printf
using Breadboard
using SLHQuantumSystems, SecondQuantizedAlgebra, Symbolics
using ControlSystemsBase
using CairoMakie

const HERE = @__DIR__
const FIG = joinpath(HERE, "figures")
mkpath(FIG)
include(joinpath(HERE, "potapov.jl"))
include(joinpath(HERE, "bridge.jl"))

hr(s) = println("\n", "="^78, "\n", s, "\n", "="^78)
fmt(z::Complex; d = 4) = @sprintf("%.*f%+.*fi", d, real(z), d, imag(z))

# SLHQS transfer matrix (annihilation basis) of an SLH at the frequencies ωs
function slh_tf(slh, ωs)
    q = QuantumStateSpace(slh, AnnihilationCreationBasis())
    T = transfer_function(q, collect(ωs))
    return [tf_matrix(T, slh.inputs, slh.outputs, k) for k in eachindex(ωs)]
end

exact_tf(sys, ωs) = [sys(im * ω) for ω in ωs]   # Breadboard: G(s) = M3 (E(-s) - M1)^-1 M2 + M4

# ============================================================================
hr("Example 1 (paper Section 7.1, Fig. 7): Breadboard tabak_example_1()")
# ============================================================================

sys1 = tabak_example_1()          # r = 0.9, 0.4, 0.8; τ = 0.1, 0.23, 0.1, 0.17 (paper Eqs. 26–28)
d1 = netdata(sys1)
println("Breadboard ScatteringSystem fields handed to the bridge:")
println("  M1 = ", real.(sys1.M1)); println("  M2 = ", real.(sys1.M2))
println("  M3 = ", real.(sys1.M3)); println("  M4 = ", real.(sys1.M4))
println("  delays = ", sys1.delays, ", u = ", sys1.u, ", y = ", sys1.y)
println("  rank M1 = ", rank(sys1.M1), " (full rank → trivial singular term, paper §8.1)")

P1 = find_poles(d1; T0 = 0.01, ωmax = 400)
nwind = winding_count(z -> charfun(d1, z), -10, 0, 400.5; n = 40000)
println("poles with |Im p| ≤ 400: ", length(P1), "; argument-principle count in [-10,0]×[-400.5,400.5]: ", nwind)
println("first poles: ", join(fmt.(P1[1:11]), ", "))

# Paper Fig. 8 orders 9, 15, 19 = all poles with |Im p| ≤ 45, 80, 100
orders1 = Dict(9 => 45.0, 15 => 80.0, 19 => 100.0)
for (n, ωm) in sort(collect(orders1))
    @assert count(p -> abs(imag(p)) <= ωm, P1) == n
end

# The order-9 model through the one-call bridge, both SLH constructions
t_series = @elapsed slh9, st9, _ = delay_to_slh(sys1; T0 = 0.01, ωmax = 45.0, name = "ex1")
t_network = @elapsed slh9n, _, _ = delay_to_slh(sys1; T0 = 0.01, ωmax = 45.0, name = "ex1", series = false)
@printf("delay_to_slh, order 9: series product %.2f s, concatenate+feedbackreduce %.2f s (first calls include compilation)\n", t_series, t_network)

println("\nOrder-9 SLH (paper Section 9): S = U, one mode per pole, κ_k = -2Re p_k, Δ_k = -Im p_k")
println("  ports: inputs ", slh9.inputs, ", outputs ", slh9.outputs)
println("  S = ", round.(slh9.S; digits = 4))
println("  mode parameters (κ, Δ, v):")
for (k, st) in enumerate(filter(s -> s[1] === :mode, st9))
    @printf("    m%-2d κ = %.4f  Δ = %+9.4f  v = [%s, %s]\n", k, -2real(st[2]), -imag(st[2]), fmt(st[3][1]; d = 3), fmt(st[3][2]; d = 3))
end
println("  L[1] = ", slh9.L[1])
println("  H = ", slh9.H)

q9 = QuantumStateSpace(slh9, AnnihilationCreationBasis())
q9n = substitute(q9, Dict())
println("\nABCD (annihilation basis, states ", state_names(q9n)[1:4], " …):")
println("  eigvals(A) for the a-states vs poles: max |λ - p| = ",
    maximum(minimum(abs.(eigvals(q9n.A) .- p)) for p in P1[1:9]))
println("  D = ", round.(q9n.D; digits = 4))

# ---------------------------------------------------------------------------
# Verification: SLHQS vs plain Potapov product vs independent ABCD cascade vs both SLH constructions
# ---------------------------------------------------------------------------
ωv = collect(range(0, 100; length = 801))
G9 = slh_tf(slh9, ωv)
G9n = slh_tf(slh9n, ωv)
A9, B9, C9, D9 = stages_abcd(st9)
res_prod = maximum(opnorm(G9[k] - stages_tf(st9, im * ωv[k])) for k in eachindex(ωv))
res_abcd = maximum(opnorm(G9[k] - (C9 * ((im * ωv[k] * I - A9) \ B9) + D9)) for k in eachindex(ωv))
res_net = maximum(opnorm(G9[k] - G9n[k]) for k in eachindex(ωv))
res_unit = maximum(opnorm(G9[k]' * G9[k] - I) for k in eachindex(ωv))
println("\nVerification (order 9, ω ∈ [0, 100], 801 points):")
@printf("  SLHQS T vs Potapov product U·B9⋯B1        max ‖ΔT‖ = %.2e\n", res_prod)
@printf("  SLHQS T vs hand ABCD cascade (paper Eq. 42) max ‖ΔT‖ = %.2e\n", res_abcd)
@printf("  series-product SLH vs feedbackreduce SLH    max ‖ΔT‖ = %.2e\n", res_net)
@printf("  unitarity of SLHQS T(iω)                    max ‖T'T - I‖ = %.2e\n", res_unit)
println("  pole of Breadboard T at p1: ‖(z-p)T(z)‖ at z = p1+1e-6: ", opnorm(1e-6 * sys1(P1[2] + 1e-6)))

# Quadrature basis (SLHQS default): x and p decouple because M1..M4 are real
qq9 = substitute(QuantumStateSpace(slh9), Dict())
Tq = transfer_function(qq9, ωv)
@printf("  quadrature basis: max|T[out1_x,in1_x] - T11| = %.1e, max|T[out1_p,in1_x]| = %.1e\n",
    maximum(abs.(Tq["out1_x", "in1_x"] .- [g[1, 1] for g in G9])), maximum(abs.(Tq["out1_p", "in1_x"])))

# ---------------------------------------------------------------------------
# Residual vs number of modes: SLHQS model vs Breadboard exact transfer function
# ---------------------------------------------------------------------------
println("\nResidual vs number of modes (Example 1): max_ω ‖T_exact(iω) - T_M(iω)‖")
Gex1 = exact_tf(sys1, ωv)
conv1 = []
for ωm in (12.0, 25.0, 55.0, 85.0, 100.0, 200.0, 400.0)
    Ps = filter(p -> abs(imag(p)) <= ωm, P1)
    st = potapov_stages(d1, Ps)
    M = length(Ps)
    tslh = @elapsed GM = M <= 39 ? slh_tf(potapov_slh_series("ex1", st, ["in1", "in2"], ["out1", "out2"]), ωv) :
        [stages_tf(st, im * ω) for ω in ωv]
    err(ωe) = maximum(opnorm(Gex1[k] - GM[k]) for k in eachindex(ωv) if ωv[k] <= ωe)
    push!(conv1, (M = M, ωm = ωm, e10 = err(10), e25 = err(25), e50 = err(50), unit = maximum(opnorm(g' * g - I) for g in GM)))
    @printf("  M = %3d (|Im p| ≤ %5.0f): ω≤10: %.4f  ω≤25: %.4f  ω≤50: %.4f  unitarity %.1e  (%s, %.1f s)\n",
        M, ωm, conv1[end].e10, conv1[end].e25, conv1[end].e50, conv1[end].unit, M <= 39 ? "SLHQS" : "product", tslh)
end

# Same, extracting the factors on the output side (T ≈ B1⋯BM·U): identical convergence for Example 1
st_out = potapov_stages(d1, filter(p -> abs(imag(p)) <= 100, P1); side = :output)
@printf("  output-side extraction, M = 19: ω≤50: %.4f\n",
    maximum(opnorm(Gex1[k] - stages_tf(st_out, im * ωv[k])) for k in eachindex(ωv) if ωv[k] <= 50))

# The paper's recipe for v (eigenvector of the residue, Section 6.2) on the input side
st_eig = potapov_stages(d1, filter(p -> abs(imag(p)) <= 100, P1); eigvec = true)
@printf("  paper's eigenvector recipe, M = 19: ω≤50: %.4f, unitarity of the product %.1e\n",
    maximum(opnorm(Gex1[k] - stages_tf(st_eig, im * ωv[k])) for k in eachindex(ωv) if ωv[k] <= 50),
    maximum(opnorm(stages_tf(st_eig, im * ω)' * stages_tf(st_eig, im * ω) - I) for ω in ωv))

# ---------------------------------------------------------------------------
# Figure 8: Example 1 transfer function and Potapov models of order 9, 15, 19 (from SLHQS)
# ---------------------------------------------------------------------------
function tf_figure(path, title, ωs, curves; nrowsblock = 2)
    f = Figure(size = (1100, 1250))
    Label(f[0, 1:2], title; fontsize = 16)
    for i in 1:2, j in 1:2
        rowm = 2(i - 1) + 1
        axm = Axis(f[rowm, j]; title = "norm of component [$(i-1),$(j-1)]", xlabel = "frequency (rad)", limits = (0, 100, 0, 1.02))
        axp = Axis(f[rowm + 1, j]; title = "phase of component [$(i-1),$(j-1)]", xlabel = "frequency (rad)", limits = (0, 100, -3.3, 3.3))
        for c in curves
            lines!(axm, ωs, [abs(g[i, j]) for g in c.G]; color = c.color, linestyle = c.ls, linewidth = c.lw, label = c.label)
            lines!(axp, ωs, [angle(g[i, j]) for g in c.G]; color = c.color, linestyle = c.ls, linewidth = c.lw)
        end
        i == 2 && j == 2 && axislegend(axm; position = :rb, labelsize = 10, framevisible = true, backgroundcolor = (:white, 0.8))
    end
    save(path, f)
end

slh_o = Dict(n => delay_to_slh(sys1; T0 = 0.01, ωmax = ωm, name = "ex1")[1] for (n, ωm) in orders1)
G_o = Dict(n => slh_tf(slh_o[n], ωv) for n in keys(orders1))
tf_figure(joinpath(FIG, "fig8_example1_potapov.png"),
    "Fig. 8 (Tabak & Mabuchi 2016): Example 1, exact T (Breadboard) and SLHQS Potapov models", ωv,
    [(G = Gex1, color = :blue, ls = :solid, lw = 1.2, label = "Original T (Breadboard)"),
     (G = G_o[9], color = :black, ls = :dash, lw = 1.2, label = "Potapov T of order 9 (SLHQS)"),
     (G = G_o[15], color = :red, ls = :dash, lw = 1.2, label = "Potapov T of order 15 (SLHQS)"),
     (G = G_o[19], color = :goldenrod, ls = :dot, lw = 2, label = "Potapov T of order 19 (SLHQS)")])
for n in (9, 15, 19)
    ωm = orders1[n]
    e = maximum(opnorm(Gex1[k] - G_o[n][k]) for k in eachindex(ωv) if ωv[k] <= ωm / 2)
    @printf("Fig 8: order %2d, max ‖ΔT‖ for ω ≤ %.0f: %.3f\n", n, ωm / 2, e)
end

# Extra: residual vs mode count
let f = Figure(size = (700, 450))
    ax = Axis(f[1, 1]; xscale = log10, yscale = log10, xlabel = "number of modes M",
        ylabel = "max ‖T_exact(iω) − T_M(iω)‖", title = "Example 1: Potapov model residual vs mode count")
    Ms = [c.M for c in conv1]
    for (key, lab, col) in ((:e10, "ω ≤ 10", :black), (:e25, "ω ≤ 25", :red), (:e50, "ω ≤ 50", :blue))
        scatterlines!(ax, Ms, [c[key] for c in conv1]; label = lab, color = col)
    end
    lines!(ax, Ms, 1.5 ./ Ms; color = :gray, linestyle = :dash, label = "1.5/M")
    axislegend(ax; position = :lb)
    save(joinpath(FIG, "fig8_convergence_vs_modes.png"), f)
end

# ============================================================================
hr("Figure 14 (Appendix D): Padé approximation of each delay, Example 1")
# ============================================================================

# Delay network with each delay replaced by a rational E_k(s) (ss); returns (A, B, C, D)
function pade_ss(d, orders)
    Es = [ss(ControlSystemsBase.pade(τ, n)) for (τ, n) in zip(d.τ, orders)]
    E = append(Es...)
    Ae, Be, Ce, De = ssdata(E)
    M1, M2, M3, M4 = real.(d.M1), real.(d.M2), real.(d.M3), real.(d.M4)
    K = inv(I - M1 * De)                 # x = K (M1 Ce xe + M2 u)
    A = Ae + Be * K * M1 * Ce
    B = Be * K * M2
    C = M3 * (Ce + De * K * M1 * Ce)
    D = M3 * De * K * M2 + M4
    return A, B, C, D
end
evalss((A, B, C, D), s) = C * ((s * I - A) \ B) + D

# Check against Breadboard's pade (uniform order per delay)
bbp = pade(sys1; order = 3)
println("my pade_ss vs Breadboard pade(sys; order = 3): max ‖ΔG‖ = ",
    maximum(opnorm(evalss(pade_ss(d1, fill(3, 4)), im * ω) - evalfr(bbp, im * ω)) for ω in (0.5, 5.0, 20.0, 60.0)))

# Paper: order per delay roughly proportional to its duration; totals 9, 15, 19
pade_orders(n) = max.(1, round.(Int, n .* d1.τ ./ sum(d1.τ)))
Gp = Dict{Int, Any}()
for n in (9, 15, 19)
    ords = pade_orders(n)
    sysp = pade_ss(d1, ords)
    Gp[n] = [evalss(sysp, im * ω) for ω in ωv]
    pp = eigvals(sysp[1])
    shifts = [minimum(abs.(pp .- p)) for p in P1 if 0 <= imag(p) <= 50]
    @printf("Padé total order %2d (per delay %s): %d states; distance from each exact pole (0 ≤ Im ≤ 50) to nearest Padé pole: %s\n",
        n, string(ords), size(sysp[1], 1), join(round.(shifts; digits = 2), ", "))
end
tf_figure(joinpath(FIG, "fig14_example1_pade.png"),
    "Fig. 14 (Tabak & Mabuchi 2016): Example 1, Padé approximation of each delay", ωv,
    [(G = Gex1, color = :blue, ls = :solid, lw = 1.2, label = "Original T (Breadboard)"),
     (G = Gp[9], color = :black, ls = :dash, lw = 1.2, label = "Padé T of order 9"),
     (G = Gp[15], color = :red, ls = :dash, lw = 1.2, label = "Padé T of order 15"),
     (G = Gp[19], color = :goldenrod, ls = :dot, lw = 2, label = "Padé T of order 19")])

# ============================================================================
hr("Example 2 (paper Section 7.2, Figs. 6, 9, 10)")
# ============================================================================

r2, t2 = 0.9, sqrt(1 - 0.9^2)
# paper Eqs. 29–31; τ = 0.1, 0.039, 0.11, 0.08. Built as a raw ScatteringSystem:
# the network of Fig. 9 has unequal per-direction delays, which @model cannot express.
sys2 = ScatteringSystem(
    ComplexF64[0 0 -r2 0; r2 0 0 0; 0 r2 0 t2; t2 0 0 0], ComplexF64[t2 0; 0 t2; 0 0; 0 -r2],
    ComplexF64[0 0 t2 0; 0 t2 0 -r2], ComplexF64[r2 0; 0 0],
    [0.1, 0.039, 0.11, 0.08], [:e1, :e2, :e3, :e4], [:in0, :in1], [:out0, :out1])
d2 = netdata(sys2)
println("rank M1 = ", rank(sys2.M1), " (singular → nontrivial singular term, paper §8.1)")
println("‖[M1 M2; M3 M4]'[M1 M2; M3 M4] - I‖ = ", opnorm([sys2.M1 sys2.M2; sys2.M3 sys2.M4]' * [sys2.M1 sys2.M2; sys2.M3 sys2.M4] - I))

P2 = find_poles(d2; T0 = 0.001, ωmax = 2000)
println("poles with |Im p| ≤ 200:")
for p in filter(p -> 0 <= imag(p) <= 200, P2)
    println("   ", fmt(p))
end
@printf("argument-principle count in [-3,0]×[-200.5,200.5]: %d (found %d); in [-40,0]×…: %d (found %d)\n",
    winding_count(z -> charfun(d2, z), -3, 0, 200.5), count(p -> real(p) >= -3 && abs(imag(p)) <= 200.5, P2),
    winding_count(z -> charfun(d2, z), -40, 0, 200.5), count(p -> abs(imag(p)) <= 200.5, P2))
pfar = P2[findfirst(p -> real(p) < -3, P2)]
println("far pole family: Re p = ", round(real(pfar); digits = 3), " = log(", round(exp(real(pfar) * 0.041); digits = 4),
    ")/(τ4-τ2); spacing ", round(2π / 0.041; digits = 2), "; residue norm at ", fmt(pfar; d = 2), ": ",
    round(opnorm(1e-7 * sys2(pfar + 1e-7)); digits = 1))

# Singular term: the feedforward delay τ2 on input In1 (paper §8.3, Fig. 11)
F2(z) = Diagonal([1, exp(-z * 0.039)])
Trest(z) = sys2(z) / F2(z)
for σ in (-10, -40, -80)
    @printf("  Re z = %4d: ‖T(z)‖ = %8.2f   ‖T(z)·F(z)^-1‖ = %.2f\n", σ, opnorm(sys2(σ + 5im)), opnorm(Trest(σ + 5im)))
end

# Figure 6: pole–zero plot
let f = Figure(size = (900, 650))
    ax = Axis(f[1, 1]; title = "Fig. 6: pole–zero plot in the s-plane (Example 2)", xlabel = "Re(s)", ylabel = "Im(s)",
        limits = (-4, 4, -200, 200))
    pz = filter(p -> abs(imag(p)) <= 200, P2)
    near = filter(p -> real(p) > -4, pz)
    scatter!(ax, real.(-conj.(near)), imag.(-conj.(near)); marker = :circle, color = :white, strokecolor = :black, strokewidth = 1, label = "zero")
    scatter!(ax, real.(near), imag.(near); marker = :xcross, color = :black, label = "pole")
    for (w, c) in ((50, :red), (100, :blue), (150, :green))
        lines!(ax, [-3, 3, 3, -3, -3], [-w, -w, w, w, -w]; color = c, linestyle = :dash)
    end
    vlines!(ax, 0; color = :gray, linewidth = 0.5); hlines!(ax, 0; color = :gray, linewidth = 0.5)
    axislegend(ax; position = :rt)
    ax2 = Axis(f[1, 2]; title = "wider view: poles at Re s ≈ $(round(real(pfar); digits = 1))", xlabel = "Re(s)", limits = (-40, 40, -200, 200))
    scatter!(ax2, real.(-conj.(pz)), imag.(-conj.(pz)); marker = :circle, color = :white, strokecolor = :black, strokewidth = 1)
    scatter!(ax2, real.(pz), imag.(pz); marker = :xcross, color = :black)
    vlines!(ax2, 0; color = :gray, linewidth = 0.5)
    colsize!(f.layout, 2, Relative(0.35))
    save(joinpath(FIG, "fig6_example2_polezero.png"), f)
end

# Figure 10: orders 4, 6, 8, 10 = poles with |Im p| ≤ 40, 70, 80, 100 (the 8th and 9th
# poles by |Im p| are the far pair at Re ≈ -35). Factors peeled off the output side,
# T ≈ B1⋯BM·U, so the singular term (on the input side) is left out of the product.
orders2 = Dict(4 => 40.0, 6 => 70.0, 8 => 80.0, 10 => 100.0)
Gex2 = exact_tf(sys2, ωv)
Grest = [Trest(im * ω) for ω in ωv]
G2o = Dict{Int, Any}()
for (n, ωm) in sort(collect(orders2))
    slh, st, Ps = delay_to_slh(sys2; T0 = 0.001, ωmax = ωm, side = :output, name = "ex2")
    @assert length(Ps) == n
    G2o[n] = slh_tf(slh, ωv)
    e(Gref, ωe) = maximum(opnorm(Gref[k] - G2o[n][k]) for k in eachindex(ωv) if ωv[k] <= ωe)
    @printf("Fig 10: order %2d: max ‖ΔT‖ ω ≤ 30: vs T %.3f, vs T·F⁻¹ %.3f;  ω ≤ 100: vs T %.3f, vs T·F⁻¹ %.3f\n",
        n, e(Gex2, 30), e(Grest, 30), e(Gex2, 100), e(Grest, 100))
end
for side in (:output, :input)
    st = potapov_stages(d2, filter(p -> abs(imag(p)) <= 2000, P2); side)
    @printf("  M = %d (all poles |Im p| ≤ 2000), %s side: max over ω ≤ 100 of ‖ΔT‖ vs T·F⁻¹ %.4f, vs F⁻¹·T %.4f, vs T %.3f\n",
        nmodes(st), side, maximum(opnorm(Grest[k] - stages_tf(st, im * ωv[k])) for k in eachindex(ωv)),
        maximum(opnorm(F2(im * ωv[k]) \ Gex2[k] - stages_tf(st, im * ωv[k])) for k in eachindex(ωv)),
        maximum(opnorm(Gex2[k] - stages_tf(st, im * ωv[k])) for k in eachindex(ωv)))
end
tf_figure(joinpath(FIG, "fig10_example2_potapov.png"),
    "Fig. 10 (Tabak & Mabuchi 2016): Example 2, exact T, T with feedforward removed, SLHQS Potapov models", ωv,
    [(G = Gex2, color = :blue, ls = :solid, lw = 1.2, label = "Original T (Breadboard)"),
     (G = Grest, color = :black, ls = :solid, lw = 1.5, label = "T with feedforward removed"),
     (G = G2o[4], color = :red, ls = :dash, lw = 1.2, label = "Potapov T of order 4"),
     (G = G2o[6], color = :goldenrod, ls = :dash, lw = 1.2, label = "Potapov T of order 6"),
     (G = G2o[8], color = :purple, ls = :dash, lw = 1.2, label = "Potapov T of order 8"),
     (G = G2o[10], color = :cyan3, ls = :dash, lw = 1.5, label = "Potapov T of order 10")])

# ============================================================================
hr("Figure 3: one beamsplitter + one delay (paper Section 4, Eq. 12), r = 0.8, τ = 1")
# ============================================================================

r3 = 0.8; t3 = sqrt(1 - r3^2)
cav = ScatteringSystem(fill(complex(r3), 1, 1), fill(complex(t3), 1, 1), fill(complex(t3), 1, 1), fill(complex(-r3), 1, 1),
    [1.0], [:e], [:in], [:out])
# (b): the same cavity followed by a feedforward delay τ = 1 on the output
cavd = ScatteringSystem(ComplexF64[r3 0; t3 0], ComplexF64[t3; -r3;;], ComplexF64[0 1], ComplexF64[0;;],
    [1.0, 1.0], [:e, :f], [:in], [:out])
T12(z) = (exp(-z) - r3) / (1 - r3 * exp(-z))
println("Breadboard vs Eq. 12: max |ΔT| = ", maximum(abs(cav(z)[1] - T12(z)) for z in (0.3 + 2im, -1 + 5im, 2 - 7im)),
    "; (b) vs Eq. 12·e^{-z}: ", maximum(abs(cavd(z)[1] - T12(z) * exp(-z)) for z in (0.3 + 2im, -1 + 5im, 2 - 7im)))
println("Eq. 13 poles p_n = (ln r + 2πin)/τ vs find_poles: max dev ",
    maximum(minimum(abs.(find_poles(netdata(cav); T0 = 1.0, ωmax = 20) .- (log(r3) + 2π * im * n))) for n in -3:3))
println("Re z → -∞: T → ", cav(-30.0 + 1im)[1], " (paper: -1/r = ", -1 / r3, ")")

# mpmath cplot colouring (hue = phase, lightness = 1 - 1/(1+|T|^0.3)), as the paper's figure
function cplot_color(w)
    isfinite(w) || return Makie.RGBf(1, 1, 1)
    h = mod((angle(w) + π) / 2π + 0.5, 1.0)
    l = 1 - 1 / (1 + abs(w)^0.3)
    return Makie.RGBf(Makie.Colors.HSL(360h, 0.8, l))
end
let xs = range(-10, 10; length = 500), ys = range(-10, 10; length = 500)
    f = Figure(size = (900, 470))
    for (j, (s, lab)) in enumerate(((cav, "(a) cavity, r = 0.8, τ = 1"), (cavd, "(b) cavity + delay τ = 1 in series")))
        ax = Axis(f[1, j]; title = lab, xlabel = "Re(z)", ylabel = "Im(z)", aspect = 1)
        image!(ax, (-10, 10), (-10, 10), [cplot_color(s(complex(x, y))[1]) for x in xs, y in ys])
    end
    Label(f[0, :], "Fig. 3: T(z) in the complex plane (hue = phase, brightness = magnitude), from Breadboard ScatteringSystems")
    save(joinpath(FIG, "fig3_complex_plane.png"), f)
end

# ============================================================================
hr("Figure 12: Fabry–Pérot cavity, time-domain step response with 1…11 modes")
# ============================================================================

# Breadboard FP model: r = 0.9 for both mirrors, one-way delay 1 (c = 1, L = 1)
fp = build_network(FP; c = 1.0, overrides = Dict("ITM" => Dict("T" => 1 - 0.81), "ETM" => Dict("T" => 1 - 0.81),
    "CAV" => Dict("L" => 1.0)))
dfp = netdata(fp)
println("FP: u = ", fp.u, ", delays = ", fp.delays, ", M1 = ", real.(fp.M1))
Pfp = find_poles(dfp; T0 = 1.0, ωmax = 20)
println("FP poles: ", join(fmt.(Pfp[1:5]), ", "), " …  (expected (ln r² + 2πin)/2: ", fmt((log(0.81) + 2π * im) / 2), ")")

# Exact response of the delay network: x(t) = M1 x(t - τ) + M2 u(t), y = M3 x(t - τ) + M4 u(t)
function delay_step_response(d, u0, ts; dt)
    n = round.(Int, d.τ ./ dt)
    nt = length(ts)
    X = zeros(ComplexF64, size(d.M1, 1), nt)
    Y = zeros(ComplexF64, size(d.M3, 1), nt)
    delayed(k) = [k - n[j] >= 1 ? X[j, k - n[j]] : 0.0im for j in eachindex(n)]
    for k in 1:nt
        xd = delayed(k)
        X[:, k] = d.M1 * xd + d.M2 * u0
        Y[:, k] = d.M3 * xd + d.M4 * u0
    end
    return Y
end
dt = 0.01
ts = collect(0:dt:50)
Yex = delay_step_response(dfp, ComplexF64[1, 0], ts; dt)

modes_list = (1, 3, 5, 7, 9, 11)
Ysim = Dict{Int, Matrix{Float64}}()
for n in modes_list
    st = potapov_stages(dfp, Pfp[1:n])
    slh = potapov_slh_series("fp", st, portname.(fp.u), portname.(fp.y))
    q = substitute(QuantumStateSpace(slh), Dict())            # quadrature basis, real ABCD
    @assert eltype(q.A) == Float64
    u = zeros(4, length(ts)); u[1, :] .= sqrt(2)               # coherent amplitude 1 in IN (x = √2 Re α)
    y, _, _ = lsim(ss(q.A, q.B, q.C, q.D), u, ts)
    Ysim[n] = [hypot(y[2i - 1, k], y[2i, k]) / sqrt(2) for i in 1:2, k in eachindex(ts)]
    err = maximum(abs.(Ysim[n] .- abs.(Yex)))
    l1 = sum(abs.(Ysim[n] .- abs.(Yex))) * dt / 50
    @printf("  %2d modes: max |Δ|y|| = %.3f, mean |Δ|y|| = %.4f, |y(50)| = (%.3f, %.3f), exact (%.3f, %.3f)\n",
        n, err, l1, Ysim[n][1, end], Ysim[n][2, end], abs(Yex[1, end]), abs(Yex[2, end]))
end
let f = Figure(size = (1200, 620))
    for (i, n) in enumerate(modes_list)
        ax = Axis(f[(i - 1) ÷ 3 + 1, (i - 1) % 3 + 1]; title = "Time domain output with $n Mode$(n == 1 ? "" : "s")",
            xlabel = "time", ylabel = "Norm of Output", limits = (0, 50, 0, 1.02))
        lines!(ax, ts, abs.(Yex[1, :]); color = (:gray, 0.6), linewidth = 0.8, label = "exact delay network")
        lines!(ax, ts, abs.(Yex[2, :]); color = (:gray, 0.6), linewidth = 0.8)
        lines!(ax, ts, Ysim[n][1, :]; color = :blue, label = "Output port 0")
        lines!(ax, ts, Ysim[n][2, :]; color = :green, label = "Output port 1")
        i == 1 && axislegend(ax; position = :rc, labelsize = 10)
    end
    Label(f[0, :], "Fig. 12: Fabry–Pérot (r = 0.9, delay 1), step into port 0; SLHQS state space (lsim) of the Potapov model")
    save(joinpath(FIG, "fig12_fabry_perot_time_domain.png"), f)
end

# ============================================================================
hr("Breadboard diagrams (Figs. 7 / 13 topologies)")
# ============================================================================
for (decl, name) in ((CoupledCavity, "fig7_coupled_cavity_diagram.png"), (FP, "fig13_fabry_perot_diagram.png"))
    try
        render(compile(decl), joinpath(FIG, name))
        println("rendered ", name)
    catch err
        println("render failed for ", name, ": ", sprint(showerror, err)[1:min(end, 300)])
    end
end

# ============================================================================
hr("Nonlinear extension (paper Section 2 / Conclusion): Kerr term on a trapped mode")
# ============================================================================
slh3, st3, _ = delay_to_slh(sys1; T0 = 0.01, ωmax = 12.0, name = "ex1")
a1 = only(operators(slh3, "m1"))
@variables χ
kerr = SLH("ex1k", slh3.subspaces, slh3.inputs, slh3.outputs, slh3.S, slh3.L, slh3.H + χ * a1' * a1' * a1 * a1)
println("SLH with Kerr term built; H has ", length(collect(kerr.H)), " terms; parameters ", parameters(kerr))
try
    QuantumStateSpace(kerr, AnnihilationCreationBasis())
catch err
    println("QuantumStateSpace(kerr): ", sprint(showerror, err))
end

println("\nDone. Figures in ", FIG)
