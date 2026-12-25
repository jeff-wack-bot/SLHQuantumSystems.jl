# Breadboard model of the same interferometer with the propagation delays kept: a 4 km
# Fabry-Perot arm (the differential arm mode; KLMTV App. B), a 10 m signal-recycling
# cavity detuned by θ = φ, and the SR mirror. Breadboard has no mechanics, so the test-mass
# motion is injected as a phase-quadrature field through a nearly perfect end mirror
# (T_ETM = 1e-6), and the radiation-pressure force is read from the amplitude quadrature it
# transmits. This gives the optical spring R_FF(Ω) with the delays, to set against the
# single-mode closed form (3.26) that the paper and the SLHQS model use.

using Breadboard

const T_ETM = 1e-6
const L_SRC = 10.0          # "l ~ 10 m", after Eq. (3.14)

@model SRIFO begin
    @component ARM = fp(ITM = (T = 0.033,), ETM = (T = 1e-6,), CAV = (L = 4000.0,))
    @component SRM = mirror(T = 0.19)
    @space SRC = SRM.f ~ ARM.IN @physics(L = 10.0) @diagram(L = 2.0)
    @port AS = SRM.b
    @port TR = ARM.OUT
    @diagram SRM = (x = -4, y = 0)
end

const F2 = OpticalField{(2,)}()

# θ = +φ makes the SRC rotation R(φ) of Eq. (3.13) in Breadboard's (q, p) = (a1, a2).
# (Breadboard's docstring folds a carrier in as θ = -ω0 L/c: its complex amplitudes use
# e^{+iωt}, the paper's e^{-iωt}; the two labelings give the same real quadrature matrices.)
build_srifo(ρ, φ, P::BCParams) = build_network(SRIFO; field = F2, overrides = Dict(
    "SRM" => Dict("T" => 1 - ρ^2), "SRC" => Dict("θ" => φ, "L" => L_SRC),
    "ARM" => Dict("ITM" => Dict("T" => P.T), "CAV" => Dict("L" => P.L))))

# Exact arm power for input power I0 at the beam splitter (I0/2 into each arm)
Parm_exact(I0, P::BCParams) = I0 / 2 * P.T / (1 - sqrt(1 - P.T))^2

# R_FF with delays, at complex Ω in the paper's convention (s = -iΩ).
# A motion x of the antisymmetric mode puts 2kA x/√2 into the phase quadrature of the
# differential mode (A² = P_arm); the force on each mirror is 2δP/c with δP = 2A δa1/√2.
# Injection through the ETM: u_p = δa2 / t_E; read-out: y_q = t_E δa1, so
# R_FF = 4 P_arm ω0 G_qp / (c² T_E).
function RFF_exact(sys, Ω, I0, P::BCParams)
    G = sys(-im * Ω)
    Gqp = blockview(sys, G, :TR, :TR)[1, 2]
    return 4 * Parm_exact(I0, P) * ω0(P) * Gqp / (P.c^2 * T_ETM)
end

# Dark-port reflection with the mirrors fixed, rows (b1, b2), columns (a1, a2); cf. (3.17)-(3.18)
reflection_exact(sys, Ω) = Matrix(conj.(blockview(sys, sys(im * Ω), :AS, :AS)))

# Resonances with delays: roots of Ω² + (4/m) R_FF(Ω) = 0, i.e. 1 - R_xx R_FF = 0 (Eq. 4.6),
# by the secant method from the single-mode roots
function resonance_exact(sys, Ωstart, I0, P::BCParams; tol = 1e-9, maxit = 60)
    h(Ω) = Ω^2 + 4 / P.m * RFF_exact(sys, Ω, I0, P)
    Ω0, Ω1 = Ωstart, Ωstart * (1 + 1e-4) + 1e-3im
    h0, h1 = h(Ω0), h(Ω1)
    for _ in 1:maxit
        Ω2 = Ω1 - h1 * (Ω1 - Ω0) / (h1 - h0)
        abs(Ω2 - Ω1) < tol * abs(Ω1) && return Ω2
        Ω0, h0, Ω1, h1 = Ω1, h1, Ω2, h(Ω2)
    end
    @warn "secant did not converge from $Ωstart"
    return Ω1
end
