# Closed forms of Buonanno & Chen, PRD 65, 042001 (2002), used to check the package results.
# All are in the paper's Fourier convention, e^{-iΩt}: a stable resonance has Im Ω < 0.
# A package transfer function G(s) evaluated at s = iω (time dependence e^{iωt}) is the
# complex conjugate of the paper's quantity at Ω = ω.

# Parameters of the paper: Sec. IV C ("L = 4 km, T = 0.033, γ = 619 s⁻¹") and
# KLMTV/BC 2001 (m = 40 kg per mirror, λ = 1.064 μm).
Base.@kwdef struct BCParams
    m::Float64 = 40.0               # mass of each arm-cavity mirror [kg]
    L::Float64 = 4000.0             # arm length [m]
    T::Float64 = 0.033              # ITM power transmissivity
    λ::Float64 = 1.064e-6           # carrier wavelength [m]
    c::Float64 = 299_792_458.0
    ħ::Float64 = 1.054_571_817e-34
end
γarm(P::BCParams) = P.T * P.c / (4P.L)                         # arm half bandwidth (Sec. III A)
ω0(P::BCParams) = 2π * P.c / P.λ
ISQL(P::BCParams) = P.m * P.L^2 * γarm(P)^4 / (4ω0(P))         # text after Eq. (4.7)

D(ρ, φ) = 1 + 2ρ * cos(2φ) + ρ^2

# Eq. (3.21): free optical resonances
Ωpm(γ, ρ, φ) = ((2ρ * γ * sin(2φ) - im * γ * (1 - ρ^2)) / D(ρ, φ),
                (-2ρ * γ * sin(2φ) - im * γ * (1 - ρ^2)) / D(ρ, φ))

# Eq. (3.26): ponderomotive rigidity is K(Ω) = -R_FF(Ω)
function RFF(Ω, I0, ρ, φ, P::BCParams)
    γ = γarm(P); Ωp, Ωm = Ωpm(γ, ρ, φ)
    return 2I0 * ω0(P) / P.L^2 * ρ * sin(2φ) / D(ρ, φ) / ((Ω - Ωp) * (Ω - Ωm))
end

# Eqs. (3.27)-(3.29)
function RZF(Ω, I0, ρ, φ, ζ, P::BCParams)
    γ = γarm(P); Ωp, Ωm = Ωpm(γ, ρ, φ); τ = sqrt(1 - ρ^2)
    k = sqrt(2I0 * ω0(P) / (P.ħ * P.L^2)) / D(ρ, φ) / ((Ω - Ωp) * (Ω - Ωm))
    R1 = -im * k * τ * sin(φ) * ((1 - ρ) * Ω + im * (1 + ρ) * γ)
    R2 = im * k * τ * cos(φ) * ((1 + ρ) * Ω + im * (1 - ρ) * γ)
    return R1 * sin(ζ) + R2 * cos(ζ)
end

Rxx(Ω, P::BCParams) = -4 / (P.m * Ω^2)                         # Eq. (3.11)

# Eqs. (3.17)-(3.18) and (3.22): free outputs and force as coefficient rows over (a1, a2)
function M0(Ω, ρ, φ, γ)
    e2b = (γ + im * Ω) / (γ - im * Ω)                          # e^{2iβ}, β = arctan(Ω/γ)
    return 1 + ρ^2 * e2b^2 - 2ρ * cos(2φ) * e2b, e2b
end
function Z0(Ω, ρ, φ, ζ, P::BCParams)
    γ = γarm(P); τ = sqrt(1 - ρ^2); M, e2b = M0(Ω, ρ, φ, γ)
    C = (1 + ρ^2) * cos(2φ) - 2ρ * real(e2b)                   # cos 2β = Re e^{2iβ} for real Ω
    pre = e2b / M
    Z1 = pre .* [C, -τ^2 * sin(2φ)]
    Z2 = pre .* [τ^2 * sin(2φ), C]
    return Z1 .* sin(ζ) .+ Z2 .* cos(ζ)
end
function F0(Ω, I0, ρ, φ, P::BCParams)
    γ = γarm(P); τ = sqrt(1 - ρ^2); M, e2b = M0(Ω, ρ, φ, γ)
    eb = sqrt(e2b)                                             # e^{iβ}, Re > 0
    k = τ * sqrt(2I0 * ħω0(P) / ((Ω^2 + γ^2) * P.L^2)) * eb / M
    return k .* [(1 - ρ * e2b) * cos(φ), -(1 + ρ * e2b) * sin(φ)]
end
ħω0(P::BCParams) = P.ħ * ω0(P)

# Eq. (4.4) without the x⁽⁰⁾ term: strain noise of the output Z_ζ, single-sided, with the
# vacuum a1, a2 of unit spectral density (Eqs. 3.23-3.24). G = -(m/4) Ω² L h.
function Sh_paper(Ω, I0, ρ, φ, ζ, P::BCParams)
    R = RZF(Ω, I0, ρ, φ, ζ, P) * Rxx(Ω, P) / (1 - Rxx(Ω, P) * RFF(Ω, I0, ρ, φ, P))
    v = Z0(Ω, ρ, φ, ζ, P) ./ R .+ F0(Ω, I0, ρ, φ, P)          # noise referred to force
    return sum(abs2, v) / (P.m / 4 * Ω^2 * P.L)^2
end
hSQL(Ω, P::BCParams) = sqrt(8P.ħ / (P.m * Ω^2 * P.L^2))      # text after Eq. (3.39)

# Buonanno & Chen 2001 (PRD 64, 042006), lossless input-output relation, as an independent
# second closed form: Eqs. (2.20)-(2.29) there, reconstructed.
function Sh_BC2001(Ω, I0, ρ, φ, ζ, P::BCParams)
    γ = γarm(P); τ = sqrt(1 - ρ^2)
    β = atan(Ω / γ)
    K = 2 * (I0 / ISQL(P)) * γ^4 / (Ω^2 * (γ^2 + Ω^2))
    C11 = (1 + ρ^2) * (cos(2φ) + K / 2 * sin(2φ)) - 2ρ * cos(2β)
    C22 = C11
    C12 = -τ^2 * (sin(2φ) + K * sin(φ)^2)
    C21 = τ^2 * (sin(2φ) - K * cos(φ)^2)
    D1 = -(1 + ρ * cis(2β)) * sin(φ)
    D2 = -(-1 + ρ * cis(2β)) * cos(φ)
    num = abs2(C11 * sin(ζ) + C21 * cos(ζ)) + abs2(C12 * sin(ζ) + C22 * cos(ζ))
    return hSQL(Ω, P)^2 / (2K * τ^2 * abs2(D1 * sin(ζ) + D2 * cos(ζ))) * num
end

# Eq. (4.7): resonances of the coupled system, roots of a quartic in Ω
function resonances_quartic(I0, ρ, φ, P::BCParams)
    γ = γarm(P); Ωp, Ωm = Ωpm(γ, ρ, φ)
    c0 = I0 * γ^3 / (2ISQL(P)) * (Ωp - Ωm)
    # Ω⁴ - (Ωp+Ωm) Ω³ + Ωp Ωm Ω² + c0
    comp = ComplexF64[0 0 0 -c0; 1 0 0 0; 0 1 0 -Ωp*Ωm; 0 0 1 (Ωp+Ωm)]
    return eigvals(comp)
end
