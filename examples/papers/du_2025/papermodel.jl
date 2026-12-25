# The paper's own equations, coded by hand from Appendix B, as the reference against which the
# SLHQuantumSystems models are compared. Units: frequencies in units of Ωm (Ωm = 1).
#
# Paper conventions: ȧ = -(iΔ + κ)a + √(2κ) a_in, so κ is the amplitude decay rate (half the
# energy decay rate); the mechanical mode has Brownian damping on p only, ṗ = … - γm p + √(2γm) ξ.

using LinearAlgebra
using ControlSystemsBase: lyap, Continuous

"""Final phonon number (B3/B9) from drift M and diffusion N; NaN if unstable (paper: white)."""
function nfin_from(M, N; imech = size(M, 1) - 1)
    maximum(real, eigvals(M)) < 0 || return (NaN, NaN, NaN)
    V = lyap(Continuous, M, N)          # M V + V Mᵀ + N = 0
    vx, vp = V[imech, imech], V[imech + 1, imech + 1]
    return ((vx + vp - 1) / 2, vx, vp)
end

# ---------------------------------------------------------------- double-sided (Sec. III, B1-B2)

"""Paper Eq. (6) effective parameters: (κtot,eff, Δeff) for the double-sided loop."""
function ds_eff(; κ1, κ2, Δa, η, φ)
    κ12 = sqrt(κ1 * κ2)
    return (κ1 + κ2 - 2κ12 * sqrt(η) * cos(φ), Δa - 2κ12 * sqrt(η) * sin(φ))
end

"""
Double-sided paper model. `g0`, `εp` = |εp,eff|; ā = εp/(iΔeff + κeff) taken real (paper).
Returns (nfin, ⟨δx²⟩, ⟨δp²⟩).
"""
function ds_paper(; κ1, κ2, Δa, η, φ, g0, εp, γm, nm, Ωm = 1.0)
    κe, Δe = ds_eff(; κ1, κ2, Δa, η, φ)
    ga = g0 * εp / abs(im * Δe + κe)
    M = -[κe -Δe 0 0;
          Δe κe sqrt(2)ga 0;
          0 0 0 -Ωm;
          sqrt(2)ga 0 Ωm γm]
    N = Diagonal([κe, κe, 0, γm * (2nm + 1)]) |> Matrix
    return nfin_from(M, N)
end

# ---------------------------------------------------------------- single-sided (Sec. IV, B5-B8)

"""
Paper Eq. (11) effective parameters for the single-sided loop with loop gain `g` (the paper has
g = √η e^{iφ}; pass another g to evaluate the same formulas with a different gain).
"""
function ss_eff(; κ1, κ2, κf, Δa, Δf, λ, g)
    κ1f = sqrt(κ1 * κf)
    κa = κ1 * (1 - 2real(g)) + κ2
    κfe = κf * (1 - 2real(g))
    Δae = Δa - 2κ1 * imag(g)
    Δfe = Δf - 2κf * imag(g)
    G = λ - im * κ1f * (1 - 2g)
    return (; κa, κfe, Δae, Δfe, G)
end

"""Eq. (13): steady-state amplitudes for a pump εp on the right mirror."""
function ss_means(e, εp)
    χa = im * e.Δae + e.κa
    χf = im * e.Δfe + e.κfe
    den = χa * χf + e.G^2
    return (χf * εp / den, -im * e.G * εp / den)
end

"""Eq. (12): the complex normal-mode energies ω̃± (ω = Re, κ = -Im)."""
function ss_normalmodes(e)
    s = sqrt(((e.Δae - e.Δfe) / 2 - im * (e.κa - e.κfe) / 2)^2 + e.G^2)
    c = (e.Δae + e.Δfe) / 2 - im * (e.κa + e.κfe) / 2
    return (c + s, c - s)
end

"""Drift M′ (B5) and diffusion N′ (B8) of the single-sided paper model."""
function ss_paper_MN(; κ1, κ2, κf, Δa, Δf, λ, r, ηex, φ, ga0, gf0, εp, γm, nm, Ωm = 1.0,
                     noise = :paper)
    t = sqrt(1 - r^2)
    η = t^2 * r^2 * ηex
    g = sqrt(η) * cis(φ)
    e = ss_eff(; κ1, κ2, κf, Δa, Δf, λ, g)
    ā, f̄ = ss_means(e, εp)
    ga, gf = ga0 * ā, gf0 * f̄
    G = e.G
    s2 = sqrt(2)
    M = -[e.κa -e.Δae -imag(G) -real(G) -s2*imag(ga) 0;
          e.Δae e.κa real(G) -imag(G) s2*real(ga) 0;
          -imag(G) -real(G) e.κfe -e.Δfe -s2*imag(gf) 0;
          real(G) -imag(G) e.Δfe e.κfe s2*real(gf) 0;
          0 0 0 0 0 -Ωm;
          s2*real(ga) s2*imag(ga) s2*real(gf) s2*imag(gf) Ωm γm]
    W2 = abs2(1 - g)                     # W1²+W2²+W3²+W4² = (r²+t²)|1 - √η e^{iφ}|²
    if noise === :consistent             # diffusion that matches the drift (vacuum FDT)
        W2 = 1 - 2real(g)
    end
    κ1f = sqrt(κ1 * κf)
    F1, F2, F3 = W2 * κ1 + κ2, W2 * κ1f, W2 * κf
    N = [F1 0 F2 0 0 0;
         0 F1 0 F2 0 0;
         F2 0 F3 0 0 0;
         0 F2 0 F3 0 0;
         0 0 0 0 0 0;
         0 0 0 0 0 γm*(2nm + 1)]
    return M, N, (; e, ā, f̄, ga, gf, η)
end

ss_paper(; kw...) = nfin_from(ss_paper_MN(; kw...)[1:2]...)
