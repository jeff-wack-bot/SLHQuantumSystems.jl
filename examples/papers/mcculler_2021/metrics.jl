# Squeezing metrics of Sec. II/IV, the analytic ideal-interferometer forms, and the
# two-transverse-mode mismatch model of Sec. VI / Appendix E-F, in plain Julia.

Rot(φ) = [cos(φ) -sin(φ); sin(φ) cos(φ)]

"""
Metrics from the observation vector m = (m_q, m_p) (Eq. 35), complex per frequency.
Returns ηΓ = |m_q|²+|m_p|² (Eq. 38), θ exact (minor singular direction, App. A),
θ36 = -atan(Re(m_q/m_p)) (Eq. 36), and Ξ = Σ₋²/(|m_q|²+|m_p|²) (Eq. A7).
"""
function mvec_metrics(mq, mp)
    A = (abs2.(mq) .+ abs2.(mp)) ./ 2
    B = (abs2.(mq) .- abs2.(mp)) ./ 2
    C = real.(mq .* conj.(mp))
    θ = (atan.(C, B) .+ π) ./ 2
    θ = mod.(θ .+ π / 2, π) .- π / 2
    θ36 = -atan.(real.(mq ./ mp))
    Ξ = 0.5 .- sqrt.(B .^ 2 .+ C .^ 2) ./ (2 .* A)
    return (; ηΓ = 2 .* A, θ, θ36, Ξ)
end

"N for squeezing (e^{2r}) at angle φ from the vector m and the unsqueezed total Nref (Eq. 32)."
function noise_from_m(mq, mp, φ, e2r, Nref)
    er = sqrt(e2r)
    sq = er .* (mq .* cos(φ) .+ mp .* sin(φ))         # m R(φ) S(r), first column
    asq = (1 / er) .* (-mq .* sin(φ) .+ mp .* cos(φ))
    return Nref .- abs2.(mq) .- abs2.(mp) .+ abs2.(sq) .+ abs2.(asq)
end

# --- Analytic ideal interferometer (Sec. IV A) ----------------------------------------------
K14(site, Ω) = -(2π * site.fsql ./ Ω) .^ 2 .* (site.γA ./ (site.γA .+ im .* Ω)) .^ 2
"Eq. (64): double-cavity reflectivity."
function r64(γA, λA, δA, γS, λS, δS, Ω)
    return ((γA - λA) .- im .* (Ω .- δA)) ./ ((γA + λA) .+ im .* (Ω .- δA)) .*
           ((γS - λS) .- im .* (Ω .- δS)) ./ ((γS + λS) .+ im .* (Ω .- δS))
end
Γ46(K, ζ) = abs2.(cosd(ζ) .* K) .+ sind(2ζ) .* abs.(K) .+ 1                  # Eq. (46)
θ47(K, ζ) = atan.(abs.(K) .- tand(ζ))                                       # Eq. (47)

# --- Two transverse modes (Eq. 71-75, App. E-F) -----------------------------------------------
"Quadrature form of the mode-mixing unitary U(Υ, ψ) (Eq. E2), on (q0, p0, q1, p1)."
function Umix(Υ, ψ)
    a = sqrt(1 - Υ); b = sqrt(Υ)
    return [a*I(2) -b*Rot(ψ); b*Rot(-ψ) a*I(2)]
end
Gouy(ψG) = [I(2) zeros(2, 2); zeros(2, 2) Rot(ψG)]
blk(A, B) = [A zeros(size(A, 1), size(B, 2)); zeros(size(B, 1), size(A, 2)) B]

"Υ_R of Eq. (81) for given ΥI, ΥO, ψR."
ΥR81(ΥI, ΥO, ψR) = 1 - abs2(1 - 2ΥI + 2 * sqrt((1 - ΥI) / (1 - ΥO)) * sqrt(ΥI * ΥO) * cis(ψR))

"Solve Eq. (81) for ΥI given the fitted ΥR, ΥO and an assumed ψR (bisection)."
function solve_ΥI(ΥR, ΥO, ψR)
    lo, hi = 0.0, 0.5
    for _ in 1:200
        mid = (lo + hi) / 2
        ΥR81(mid, ΥO, ψR) < ΥR ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""
Squeezing path through the two-mode model at one frequency.
HR: 2×2 two-photon reflection of the interferometer for LG0 (from SLHQS), TR: 2×k its loss
columns. LG1 reflects promptly (r_hom = 1). Returns the readout row vectors for the squeezed
LG0 input (2), the LG1 vacuum input (2) and the interferometer losses (k), without ηI, ηO.
"""
function twomode_row(HR, TR, ζ, ΥI, ψI, ΥO, ψO, ψG)
    UI = Umix(ΥI, ψI); UO = Umix(ΥO, ψO)
    H4 = UO * Gouy(ψG) * UI' * blk(HR, Matrix(1.0I, 2, 2)) * UI       # Eq. (74)/(F2)
    T4 = UO * Gouy(ψG) * UI' * [TR; zeros(2, size(TR, 2))]
    v = [sind(ζ) cosd(ζ) 0 0]
    return (v * H4, v * T4)
end
