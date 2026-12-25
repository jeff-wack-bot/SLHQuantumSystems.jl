# SLHQuantumSystems model of the signal-recycled interferometer of Buonanno & Chen 2002.
#
# The differential (antisymmetric) arm mode is one cavity mode, `cav`, coupled to the
# antisymmetric mirror coordinate `tm` (reduced mass m/4, Eq. 3.9). The signal-recycling
# cavity and mirror are a static two-port, `src`: the SRC is short (Ωl/c neglected, as in
# the paper after Eq. 3.14), so it is a phase e^{iφ} each way and the mirror is the
# reflect/transmit matrix of Eqs. (3.15)-(3.16). Closing the loop arm ↔ SRC with
# feedbackreduce gives the detuned "signal-recycled" mode.

using SLHQuantumSystems, SecondQuantizedAlgebra, Symbolics

function build_slh()
    # γ: arm half bandwidth; g: linearized optomechanical coupling (∝ √I0); ħ;
    # ℓ, x0: optional damping of the test mass (Fig. 10), ℓ = λ; cφ, sφ = cos φ, sin φ;
    # ρ, τ = SR mirror amplitude reflectivity and transmissivity.
    @variables γ g ħ ℓ x0 cφ sφ ρ τ
    subs = [OpticalMode("cav"), MechanicalMode("tm", PhaseSpace)]
    a, = operators(subs, "cav")
    x, p = operators(subs, "tm")
    μ, = parameters(subs, "tm")                     # the reduced mass, m/4

    # Arm: S = -1 so that the arm reflectivity is +1 on resonance, e^{2iβ} in Eq. (3.12).
    # Second channel: L = √λ (x/x0 + i x0 p) damps x and p at rate λ, which turns the free
    # mass into R^C_xx = -4/(m(Ω+iλ)²), Eq. (5.20). It is zero (ℓ = 0) except for Fig. 10.
    arm = SLH("arm", subs, ["in", "dampin"], ["out", "dampout"],
              [-1 0; 0 1],
              [sqrt(2γ) * a, sqrt(ℓ) / x0 * x + im * sqrt(ℓ) * x0 * p],
              ħ * p^2 / (2μ) - g * x * (a + a'))

    # SRC + SRM: inputs (a: from outside, d: from the arm), outputs (c: to the arm, b: out).
    # c = e^{iφ}(τ a + ρ e^{iφ} d), b = τ e^{iφ} d - ρ a   [Eqs. (3.13)-(3.16)]
    e = cφ + im * sφ
    src = SLH("src", Subspace[], ["a", "d"], ["c", "b"], [e*τ e^2*ρ; -ρ τ*e], [0, 0], 0)

    sys = concatenate("ifo", arm, src)
    return feedbackreduce(sys, "arm_out" => "src_d", "src_c" => "arm_in")
end

# Parameter values for the symbolic QuantumStateSpace. g² = I0 ω0 / (2ħ L² γ): from
# g = (ω0/L) √N / √2, with N = P_arm (2L/c)/(ħω0) photons in each arm and P_arm = 2I0/T.
function parameter_values(P::BCParams; I0, ρ, φ, λ = 0.0)
    return Dict(:arm_γ => γarm(P), :arm_g => sqrt(I0 * ω0(P) / (2P.ħ * P.L^2 * γarm(P))),
                :arm_tm_m => P.m / 4, :arm_ħ => P.ħ, :arm_ℓ => λ, :arm_x0 => 1e-17,
                :src_cφ => cos(φ), :src_sφ => sin(φ), :src_ρ => ρ, :src_τ => sqrt(1 - ρ^2))
end

function numeric_qss(qss, P::BCParams; kw...)
    d = parameter_values(P; kw...)
    # parameters(qss) also lists the subspace parameters (cav_L), which appear nowhere
    return substitute(qss, Dict(v => d[Symbol(v)] for v in parameters(qss) if haskey(d, Symbol(v))))
end

# Resonances in the paper's convention: a state-space eigenvalue s (time dependence e^{st})
# is Ω = i s (e^{-iΩt}).
resonances(nq) = im .* eigvals(Matrix{ComplexF64}(nq.A))

# Response functions from the transfer function at real ω, in the paper's convention
# (complex conjugate of the package's s = iω result). States as inputs are unit kicks of
# their time derivative: d(tm_p)/dt = F/ħ, so a force F enters column :arm_tm_p with 1/ħ.
function responses(nq, ω, P::BCParams)
    T = transfer_function(nq, ω)
    χ = conj.(T[:arm_tm_x, :arm_tm_p]) ./ P.ħ            # x / F_ext, closed loop
    Rff = -P.m / 4 .* ω .^ 2 .- 1 ./ χ                    # 1/χ = 1/R_xx - R_FF
    return T, χ, Rff
end

# Strain noise for homodyne angle ζ, Z_ζ = b1 sin ζ + b2 cos ζ (Eq. 3.2), with b1, b2 the
# x, p quadratures of the output port. Single-sided, vacuum spectral density 1 per quadrature.
function strain_noise(T, ω, ζ, P::BCParams)
    out(col) = sin(ζ) .* T["src_b_x", col] .+ cos(ζ) .* T["src_b_p", col]
    signal = out(:arm_tm_p) ./ P.ħ .* (P.m / 4 .* ω .^ 2 .* P.L)    # |G| = (m/4) Ω² L h
    return (abs2.(out("src_a_x")) .+ abs2.(out("src_a_p"))) ./ abs2.(signal)
end
