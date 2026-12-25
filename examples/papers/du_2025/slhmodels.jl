# SLH models of the Fano-mirror optomechanical cavity and its two coherent-feedback loops,
# built with SLHQuantumSystems (and the passive loop optics with Breadboard).
#
# Conventions. Every port has S = -1, so that the SLH equations coincide with the paper's
# input-output convention ȧ = … + √(2κ) a_in, a_out = √(2κ) a - a_in (Gardiner). L = √(2κ) a,
# so the paper's κ (amplitude decay rate) is half the SLH energy decay rate. The mechanical mode
# is a PhaseSpace mode (dimensionless x, p, [x, p] = i) with a Lindblad bath L = √γm (x + ip)/√2
# (rotating-wave damping γm/2 on x and on p); the paper has Brownian damping γm on p only.

using SLHQuantumSystems, SecondQuantizedAlgebra, Symbolics, LinearAlgebra, Breadboard
using ControlSystemsBase: lyap, Continuous

const minusI(n) = -Matrix{Int}(I, n, n)

# ------------------------------------------------------------------ components

"""Pure-scattering SLH element with no modes."""
scatterer(name, ports, S) = SLH(name, Subspace[], ports, ports, S, zeros(Int, length(ports)), 0)
beamsplitter2(name, e, ẽ) = scatterer(name, ["a", "b"], [e ẽ; ẽ -e])      # e = √η (a→a)
phaseshift(name, c, s) = SLH(name, Subspace[], ["in"], ["out"], [c + im * s], [0], 0)  # c + is = e^{iφ}
circulator3(name) = scatterer(name, ["p1", "p2", "p3"], [0 0 1; 1 0 0; 0 1 0])     # p1→p2→p3→p1

"""
The double-sided system of Sec. III: a single cavity mode with ports L (κ1) and R (κ2), a
mechanical mode, and the linearized coupling ga(a + a†)x with ga real (paper: ā taken real).
"""
function fp_cavity()
    subs = [OpticalMode("a"), MechanicalMode("m", PhaseSpace)]
    a, = operators(subs, "a"); x, p = operators(subs, "m")
    @variables Δa κ1 κ2 Ωm γm ga
    H = Δa * a' * a + Ωm / 2 * (x^2 + p^2) + ga * (a' + a) * x
    L = [sqrt(2κ1) * a, sqrt(2κ2) * a, sqrt(γm) * (x + im * p) / sqrt(2)]
    return SLH("cav", subs, ["L", "R", "th"], ["L", "R", "th"], minusI(3), L, H)
end

"""
The Fano-mirror system of Eq. (1)-(2), linearized: cavity mode a, Fano mode f, mechanics x, p.
Both optical modes leak into the left port (Fano mirror), which gives the dissipative coupling
κ1f = √(κ1κf); a also leaks through the right mirror (κ2). `nports = 2` splits the left port into
two ports A, B with amplitudes r and t (the giant-atom form of the single-sided loop).
"""
function fano_system(; split = nothing)
    subs = [OpticalMode("a"), OpticalMode("f"), MechanicalMode("m", PhaseSpace)]
    a, = operators(subs, "a"); f, = operators(subs, "f"); x, p = operators(subs, "m")
    @variables Δa Δf λ κ1 κ2 κf Ωm γm gar gai gfr gfi
    H = Δa * a' * a + Δf * f' * f + Ωm / 2 * (x^2 + p^2) + λ * (a' * f + f' * a) +
        ((gar + im * gai) * a' + (gar - im * gai) * a) * x +
        ((gfr + im * gfi) * f' + (gfr - im * gfi) * f) * x
    L1 = sqrt(2κ1) * a + sqrt(2κf) * f
    Lm = sqrt(γm) * (x + im * p) / sqrt(2)
    if split === nothing
        return SLH("fano", subs, ["L", "R", "th"], ["L", "R", "th"], minusI(3),
                   [L1, sqrt(2κ2) * a, Lm], H)
    end
    r, t = split
    return SLH("fano", subs, ["A", "B", "R", "th"], ["A", "B", "R", "th"], minusI(4),
               [r * L1, t * L1, sqrt(2κ2) * a, Lm], H)
end

# ------------------------------------------------------------------ feedback networks

"""Double-sided loop (Fig. 2): out L → loss beamsplitter (√η) → phase φ → in R."""
function double_sided()
    @variables η φ
    net = concatenate("ds", fp_cavity(), beamsplitter2("bs", sqrt(η), sqrt(1 - η)),
                      phaseshift("ph", cos(φ), sin(φ)))
    return feedbackreduce(net, "cav_L" => "bs_a", "bs_a" => "ph_in", "ph_out" => "cav_R")
end

"""
Single-sided loop optics (Fig. 4) as an SLH network of pure-scattering elements: controllable
beam splitter (ports P1 = mirror side, P2 = 4th port, Q1 = r path, Q2 = t path), two circulators,
the loss beam splitter (√ηex) and the loop phase. Symbols are kept polynomial (r, t, e = √ηex,
ẽ = √(1-ηex), c + is = e^{iφ}); see the package notes for why.
"""
function single_sided_optics()
    @variables r t e ẽ c s
    cbs = scatterer("cbs", ["P1", "P2", "Q1", "Q2"], [0 0 r t; 0 0 t -r; r t 0 0; t -r 0 0])
    net = concatenate("net", cbs, circulator3("ca"), circulator3("cb"), beamsplitter2("loss", e, ẽ),
                      phaseshift("ph", c, s))
    return feedbackreduce(net, "cbs_Q1" => "ca_p1", "ca_p1" => "cbs_Q1",
                          "cbs_Q2" => "cb_p2", "cb_p2" => "cbs_Q2",
                          "ca_p2" => "loss_a", "loss_a" => "ph_in", "ph_out" => "cb_p1")
end

"""
Single-sided loop, physical (the mirror port is a single spatial mode, so light promptly reflected
by the mirror goes round the loop again): Fano system ⊞ loop optics, mirror port closed both ways.
"""
function single_sided_exact(optics = single_sided_optics(); mirrorport = "net_cbs_P1")
    sys = concatenate("ss", fano_system(), optics)
    return feedbackreduce(sys, "fano_L" => mirrorport, mirrorport => "fano_L")
end

"""
Single-sided loop, giant-atom form: the CBS splits the mirror emission into two ports with
amplitudes r, t (A → loop, B ← loop) with no prompt A ↔ B scattering. This reproduces the drift
of the paper's Eq. (11) exactly (checked in model.jl).
"""
function single_sided_giant()
    @variables r t e ẽ c s
    sys = concatenate("ga", fano_system(split = (r, t)), beamsplitter2("loss", e, ẽ),
                      phaseshift("ph", c, s))
    return feedbackreduce(sys, "fano_A" => "loss_a", "loss_a" => "ph_in", "ph_out" => "fano_B")
end

# ------------------------------------------------------------------ Breadboard loop optics

@model SSFB begin
    @component CBS = beamsplitter(T = 0.5)
    @component FA = circulator()
    @component FB = circulator()
    @component LBS = beamsplitter(T = 0.9)
    @connect CBS.W ~ FA.p1
    @connect FA.p2 ~ LBS.N
    @space LOOP = LBS.S ~ FB.p1 begin
        @physics L = 1.0
        @diagram L = 2.0
    end
    @connect FB.p2 ~ CBS.S
    @port MIR = CBS.N
    @port DUMP = CBS.E
    @port TOP = FA.p3
    @port BOT = FB.p3
    @port LW = LBS.W
    @port LE = LBS.E
    @diagram begin
        CBS = (x = 0, y = 0)
        FA = (x = -2, y = 0, rot = 90)
        LBS = (x = -2, y = 3)
        FB = (x = 0, y = -2)
    end
end

"""The loop optics from Breadboard at frequency ω (rad/s; 0 = the Markov limit), loop length L."""
function breadboard_optics(r, ηex, φ; L = 0.0, ω = 0.0)
    bb = build_network(SSFB; overrides = Dict("CBS" => Dict("T" => 1 - r^2), "LBS" => Dict("T" => ηex),
                                              "LOOP" => Dict("θ" => φ, "L" => L)))
    S = bb(im * ω)
    return bb, S, scatterer("bb", string.(bb.u), S)
end

# ------------------------------------------------------------------ numerics from a state space

"""A, B of a QuantumStateSpace as real Num matrices (imaginary parts must vanish)."""
function realABCD(q)
    # imaginary parts are either exactly zero or round-off from numeric (complex) S entries;
    # tofloat checks the numbers after compilation
    re(x) = x isa Complex ? real(x) : x
    return [Num.(re.(Symbolics.value.(M))) for M in (q.A, q.B, q.C, q.D)]
end

"""Every symbol in the ABCD matrices. (parameters(q) fails when an entry is a Complex{Num} with a
round-off imaginary part: abcd.jl:120 vcat's the entries into a Vector{Num}.)"""
function allvars(q)
    vs = Set{Any}()
    for M in (q.A, q.B, q.C, q.D), x in M, part in (real(x), imag(x))
        union!(vs, Symbolics.get_variables(Symbolics.unwrap(Num(part))))
    end
    return Num.(collect(vs))
end

"""Compile A and B of `q` into a function of the parameter vector `ps` (in that order)."""
function compile_AB(q, ps)
    A, B, _, _ = realABCD(q)
    fA = build_function(A, ps; expression = Val(false))[1]
    fB = build_function(B, ps; expression = Val(false))[1]
    return tofloat ∘ fA, tofloat ∘ fB
end

# the compiled functions return ComplexF64 matrices (the entries were Complex{Num} with a zero
# imaginary part); check and drop it
function tofloat(M)
    eltype(M) <: Real && return M
    maximum(abs ∘ imag, M; init = 0.0) <= 1e-9 * max(1.0, maximum(abs, M; init = 0.0)) || error("complex drift/input matrix")
    return real.(M)
end

"""
Steady-state covariance V and phonon number from numeric A, B with vacuum on every input
except the thermal port `thport` (occupation nm). Returns (nfin, ⟨x²⟩, ⟨p²⟩) or NaNs if unstable.
"""
function nfin_ss(A, B, innames, statenames, thport, nm; mech = :m)
    maximum(real, eigvals(A)) < 0 || return (NaN, NaN, NaN)
    nin = [startswith(n, thport) ? nm + 0.5 : 0.5 for n in innames]
    V = lyap(Continuous, A, B * Diagonal(nin) * B')
    ix = findfirst(==(Symbol(mech, "_x")), statenames)
    ip = findfirst(==(Symbol(mech, "_p")), statenames)
    return ((V[ix, ix] + V[ip, ip] - 1) / 2, V[ix, ix], V[ip, ip])
end

"""Appendix D: the Fano system with the double-sided loop (out L → loss BS → phase → in R)."""
function fano_double_sided()
    @variables η φ
    net = concatenate("fds", fano_system(), beamsplitter2("bs", sqrt(η), sqrt(1 - η)),
                      phaseshift("ph", cos(φ), sin(φ)))
    return feedbackreduce(net, "fano_L" => "bs_a", "bs_a" => "ph_in", "ph_out" => "fano_R")
end
