# Parameters of McCuller et al., PRD 104, 062006 (2021), Table I (published version).
# Rates are angular [rad/s]. The arXiv version's Table I lists different detunings
# (δA/2π = 10.1 / 11.2 Hz, ΔLs = +1.02 / +1.23 nm); the published values are used here.

const ħ = 1.054571817e-34
const c0 = 299_792_458.0
const λ0 = 1064e-9
const k0 = 2π / λ0
const ω0 = c0 * k0

dB(x) = 10^(x / 10)

const SITES = Dict(
    "LLO" => (
        name = "LLO",
        Ta = 0.0148, La = 3995.0, Λa = 80e-6,
        Ts = 0.325, Ls = 55.0, Λs = 1000e-6,    # Table I gives Λs ≲ 3000 ppm; 1000 ppm chosen
        m = 39.9, PA = 200e3, fsql = 33.0,
        γA = 2π * 450.0, γS = 2π * 80e3,
        ΔLs = -1.02e-9, δA = 2π * -32.3,
        e2r = dB(9.7),                         # injected anti-squeezing e^{2r}
        ΥO = 0.02, ΥR = 0.12, ΛIO = 0.31,
        ζs = [-13.0, 0.0],                     # readout angles [deg] shown in Fig. 3A
        φk = [-3.9, 1.4, 10.8, 33.3, 58.9, -69.2, -34.1, -22.7, -19.6, -17.0, -14.1],  # Fig. 3A legend
        φfig2 = [-3.9, 1.4, 33.3, -22.7, -69.2],                                       # Fig. 2A legend
    ),
    "LHO" => (
        name = "LHO",
        Ta = 0.0142, La = 3995.0, Λa = 80e-6,
        Ts = 0.325, Ls = 55.0, Λs = 1000e-6,
        m = 39.9, PA = 190e3, fsql = 30.0,
        γA = 2π * 410.0, γS = 2π * 80e3,
        ΔLs = -1.23e-9, δA = 2π * -37.3,
        e2r = dB(8.7),
        ΥO = 0.04, ΥR = 0.35, ΛIO = 0.34,
        ζs = [0.0],
        φk = [4.5, 15.7, 22.3, 29.3, 49.4, 67.4, -70.6, -53.3, -38.2, -26.2, -16.8, -3.5],
        φfig2 = [4.5, 15.7, 29.3, -38.2, -70.6],
    ),
)

# Readout efficiency ηO. The paper fits only ΛIO = 1 - ηI ηO. ηO = 0.72 is inferred here from
# the level of the shot-noise curve of Fig. 2A (1.87e-20 m/√Hz read at 30 Hz, against
# 1.59e-20/√ηO from the ideal formula); the rest of ΛIO is put at the injection.
const ηO_ASSUMED = 0.72

# Squeezer (OPO) linewidth: not given in the paper. Any value ≫ 5 kHz gives a flat spectrum in band.
const κOPO = 2π * 5e6

"Normalized nonlinear gain y from the injected anti-squeezing e^{2r} = 1 + 4y/(1-y)^2 (Eq. 3)."
function gain_from_e2r(e2r)
    a = e2r - 1                     # 4y = a (1-y)^2  →  a y² - (2a+4) y + a = 0
    return ((2a + 4) - sqrt((2a + 4)^2 - 4a^2)) / (2a)
end

"""
Numeric values for the SLHQS interferometer parameters of a site.

Mapping (see README): the lossless coupled-cavity poles are placed at γA and γS
(κs = 2(γA+γS), g = √(γA γS)), which reproduces Eq. (64) exactly when losses and detuning vanish.
The SRC detuning Δs is set so that the induced arm detuning g²Δs/(κs/2)² equals Table I's δA.
The mechanical coordinate is DARM, ΔL = Lx - Ly, with reduced mass μ = m/4, in units of
x0 = √(ħ/(μ·1 rad/s)), so that H = p²/2 (rad/s) and the coupling is Gx = (G/√2)·x0,
G = (ω0/La)√n̄, n̄ = 2 PA La/(c ħ ω0) the arm photon number.
The arm power is taken from Ωsql of Table I through Ωsql² = 16 k PA/(m La γA) (Eqs. 12, 14).
"""
# Sign of Δs relative to -δA; fixed in model.jl by the sign of the detuning dip of θ in Fig. 3
const DSIGN = Ref(1.0)

function slh_values(site; detuned = true, rp = true, lossy = true, dsign = DSIGN[])
    γA, γS = site.γA, site.γS
    κs = 2 * (γA + γS)
    g = sqrt(γA * γS)
    Δs = detuned ? -dsign * site.δA * (κs / 2)^2 / g^2 : 0.0
    μ = site.m / 4
    x0 = sqrt(ħ / μ)
    # Ωsql from Table I: Ωsql² = 16 k PA /(m La γA) (Eq. 12, 14), so the implied power is
    PA = site.fsql^2 * (2π)^2 * site.m * site.La * γA / (16 * k0)
    n̄ = 2 * PA * site.La / (c0 * ħ * ω0)
    G = (ω0 / site.La) * sqrt(n̄)
    Gx = rp ? G / sqrt(2) * x0 : 0.0
    κla = lossy ? c0 * site.Λa / (2 * site.La) : 0.0
    κls = lossy ? c0 * site.Λs / (2 * site.Ls) : 0.0
    return (; κs, g, Δs, Gx, κla, κls, μ, x0, PA, G)
end
