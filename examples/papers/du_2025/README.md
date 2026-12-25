# Du, Monsel, Wieczorek & Splettstoesser 2025: coherent feedback for a Fano-mirror optomechanical cavity

L. Du, J. Monsel, W. Wieczorek, J. Splettstoesser, "Coherent feedback control for cavity optomechanical
systems with a frequency-dependent mirror", Phys. Rev. A 111, 013506 (2025).

Run with `julia --project=examples/papers examples/papers/du_2025/model.jl` (about 100 s after package loading). Files:

- `slhmodels.jl`: the SLH components, the two feedback networks, the Breadboard loop optics, and the
  covariance and compile helpers.
- `papermodel.jl`: the paper's Appendix B equations, coded by hand, used as the reference.
- `model.jl`: prints the systems, runs the checks and writes `figures/`.

## System

**Fano-mirror cavity (Eq. 1–2, linearized).** It has three subspaces: cavity mode `a`, Fano (guided) mode `f`, and the mechanics
`m` (`MechanicalMode(PhaseSpace)`, dimensionless x, p, [x, p] = i).

    H = Δa a†a + Δf f†f + Ωm/2 (x² + p²) + λ(a†f + f†a) + (ga a† + ga* a) x + (gf f† + gf* f) x
    L = [ √(2κ1) a + √(2κf) f ,  √(2κ2) a ,  √γm (x + i p)/√2 ]      ports L (Fano mirror), R, th
    S = −I

Both optical modes leak into the same left port. This gives the dissipative coupling κ1f = √(κ1κf) and
G = λ − iκ1f without writing it by hand. ga and gf are complex (`gar + i gai` etc.).

**Conventions.** S = −1 at every port makes the SLH equations coincide with the paper's
ȧ = … + √(2κ) a_in, a_out = √(2κ) a − a_in. The paper's φ is then the phase of the SLH phase shifter,
with no offset. The paper's κ is the amplitude decay rate, so the SLH energy rate is 2κ (L = √(2κ) a). All
frequencies are in units of Ωm.

The mechanical bath is a Lindblad port with damping γm/2 on both x and p. The paper uses Brownian damping γm on p only,
which no Lindblad L can give (see Package notes). The thermal input of port `th` has (n̄m + ½) in each
quadrature. Every other input is vacuum (½).

**Double-sided loop (Fig. 2).** The cavity has no Fano mode. Out `L` → beam splitter (√η, loss port `bs_b`) →
phase e^{iφ} → in `R` (`double_sided()`, slhmodels.jl).

**Single-sided loop (Fig. 4).** This loop is built in three ways:

1. *Physical loop* (`single_sided_exact`). The Fano port is closed both ways onto the loop optics: a
   controllable beam splitter (r, t), two circulators, the loss beam splitter (√ηex) and the phase.
   The optics are built twice, once from SLH scattering elements (`single_sided_optics`) and once from a
   Breadboard `@model SSFB` (`breadboard_optics`). The mirror → loop → mirror element is
   g = r t √ηex e^{iφ}, so η = |g|² = r²t²ηex as in the paper. The mirror's prompt reflection (S = −1)
   sends light round the loop again, so `feedbackreduce` sees S_xy = −g.
2. *Giant-atom loop* (`single_sided_giant`). The mirror emission is split into two ports with amplitudes
   r and t, in cascade through the loop, with no prompt A ↔ B scattering. Its drift is exactly the
   paper's Eq. (11)/(B5) (Verification b).
3. *Paper equations* (`papermodel.jl`): (11), (13), (B5), (B8).

**Parameters.** Fig. 3 caption: κ1/2π = 0.25 MHz, Ωm/2π = 0.13 MHz, γm/2π = 0.12 Hz, g0/2π = 50 Hz,
|εp,eff|/2π = 80 MHz, n̄m = 9.6e4. Fig. 5 caption: Ωm/2π = 1.3 MHz, κ1/2π = 20 THz, κ2/2π = 0.6 GHz,
κf/2π = 1.08 GHz, γm/2π = 5 mHz, λ/2π = 7 GHz, Δa = 30Ωm, ga0 = 6.5e−5Ωm, gf0 = −1.6e−4Ωm, φ = π,
ηex = 0.9, n̄m = 1e5, εp/2π = 80 GHz. Fig. 10 caption for Appendix D. The mean fields come from the DC response of the optical
block to a pump through port R (β = εp/√(2κ2)), and then ga = ga0 ā, gf = gf0 f̄. For the double-sided
case ga = g0|ā| is taken real, as in the paper.

## Input–output relations

The double-sided `feedbackreduce` gives

    H_eff = (Δa − 2√(κ1κ2η) sin φ) a†a + …,
    L_out = (√(2κ2) − √(2κ1η) e^{iφ}) a ,
    L_loss = √(2κ1(1−η)) a ,

and a drift damping of κ1 + κ2 − 2√(κ1κ2η) cos φ. This is Eq. (6): κtot,eff and Δeff agree to 12 digits,
and the diffusion BBᵀ/2 equals κtot,eff as in (B2). The I/O map to the remaining outputs (`cav_R`, `cav_th`,
`bs_b`) is the `QuantumStateSpace` C, D printed by `model.jl`.

For the giant-atom single-sided loop, H has Δa,eff = Δa − 2κ1 rt√ηex sin φ, coherent coupling
λ − 2√(κ1κf) rt√ηex sin φ and Δf,eff likewise, and the damping is κ1(1 − 2√η cos φ) + κ2. This is Eq. (11) term by term.

For the physical loop, `feedbackreduce` gives the paper's formulas with √η e^{iφ} replaced by
**g/(1+g)**. At r = 0.6, φ = 0.7π this gives κa,eff = 1.8145825178e7 from both SLH and the closed form, while the
paper's first-order κa,eff = 2.362e7. The paper's Eq. (9) uses a_out = L − a_in with the
input *before* feedback, so it keeps only the first pass round the loop. Its diffusion (B8) uses
|1 − √η e^{iφ}|² while its drift uses 1 − 2√η cos φ. They differ by κ1η, so the paper's equations put
the optical modes at n_a = 0.058 with vacuum inputs and no mechanics. A physical model gives 0 (SLH: 0 to 1e−12).

Appendix D (Fano cavity plus double-sided loop): the SLH eigenvalues match Eq. (D1) with the cascaded,
asymmetric coupling G′ = G + 2iκ2f√η e^{iφ} to 5e−10 relative.

## Figures

The paper's figure images were not available, only its text, so the axis ranges are my choice. The comparisons
are against numbers quoted in the text.

| Paper fig. | File | Status |
|---|---|---|
| 3 (a–d) | `figures/fig3_double_sided.png` | Reproduced. (b) φ = 0: min n_fin = 0.580 at η = 0.919 (paper eqs), 0.568 with SLH. The text says ≈ 0.59 at η ≈ 0.92. (c)/(d): the minimum is at κ2/κ1 ≈ 0.8–0.9, and the text says ≈ 1. The green φ in (b) is not given; I used −0.1π. |
| 5 (a–c) | `figures/fig5_single_sided.png` | Reproduced. At δ = −50Ωm the minimum is n_fin = 0.545 at r = 0.71 (η = 0.225), and the text says the optimum is near r = √0.5. Without feedback (r = 0) n_fin = 2.3. At the minimum ω−/Ωm = 0.87, κ−/Ωm = 0.99. The text says ω−/Ωm ≈ 1.1 at the minimum; for the 2D map, (a) gives δ = −50 with ω− near 1. The n_fin < 1 region is a narrow δ band (about −50.9 to −49.8 near r = 0.7, read from the map), next to the instability at δ ≳ −49. (b) also shows the SLH giant-atom (0.456) and physical-loop (0.222) curves. |
| 6 (a, b) | `figures/fig6_lambda.png` | Reproduced. At r = 0.7, n_fin < 1 for λ/Ωm in 5317–5411 (paper eqs), so the tolerance is ±0.9 %. That is narrower than "moderate deviation" suggests. |
| 7 (a–c) | `figures/fig7_linewidth_phase_efficiency.png` | Reproduced. (a) κ−/Ωm at r = 0.7: 36.6 (φ = 0) and 0.99 (φ = π). Eq. (12) and the SLH eigenvalues agree to 3e−9. (b) the n_fin < 1 region spans φ ≈ 0.5π–1.3π. (c) the smallest ηex with n_fin < 1 is 0.16, and the text says 0.2 still works. |
| 9 (a, b) | `figures/fig9_equipartition.png` | Reproduced: ⟨δx²⟩ ≈ ⟨δp²⟩ in the n_fin < 1 regions. |
| 10 | `figures/fig10_double_sided_fano_modes.png` | Reproduced from SLH eigenvalues. For κ2/2π = 0.6 GHz, ω− varies only between 2.65Ωm and 2.75Ωm over all η, φ. For κ2 = κ1 it varies strongly. |
| 1, 2, 4, 8, 11 | — | Schematics, not reproduced. `figures/loop_optics_breadboard.png` is Breadboard's rendering of the loop optics. |
| 12, 13 | — | Not attempted. |

The 2D maps show the paper equations next to the SLH giant-atom model, which has the paper's drift and
physically consistent noise. The SLH model gives lower n_fin (0.456 vs 0.545 at the optimum, and
1037 vs 931 grid points below 1 in Fig. 5a) because the paper's noise is larger by κ1η. The physical
loop (g → g/(1+g)) cools further, to n_fin = 0.222 at r = 0.70. Its κ− at φ = π falls to 0.70Ωm, against
0.99 from Eq. (12) (Fig. 7a). The paper's conclusions about single-sided feedback hold, and are stronger,
in the physical model.

## Verification

All of these are printed by `model.jl` (section 3).

- (a) Double-sided SLH drift vs Eq. (6): equal to 12 digits. Diffusion vs (B2): equal.
- (b) Giant-atom SLH drift vs hand-coded (B5): optical block 2.5e−16 relative, optomechanical blocks 2e−17.
- (c) Mean fields from the SLH DC response vs Eq. (13): 7.5e−14 relative.
- (d) Physical-loop `feedbackreduce` vs the closed form with g/(1+g): equal to 10 digits.
- (e) SLH-built loop optics vs Breadboard loop optics: mirror column equal (0.0 difference), both
  unitary to 3e−16. A 1 m loop at ω = Ωm changes S[mirror, mirror] by 1.2e−2 (Breadboard delay),
  which checks the zero-delay assumption.
- (f) n_fin at δ = −50, r = 0.7: SLH 0.45625 vs paper drift with consistent noise 0.45632 (1.6e−4; the
  difference is Lindblad vs Brownian mechanical damping). Double-sided: 0.568 vs 0.580 (2.1e−2, same cause,
  larger because γm/Ωm is larger there). In the Fig. 3a map the largest difference is 9 %, near the
  instability edge, and the stable/unstable sets agree at all 25 921 points.
- (g) Conditioning (κ1/γm ≈ 4e15): Float64 `lyap` vs BigFloat Kronecker solve, 5.6e−11 relative.
- (h) Normal modes: Eq. (12) vs SLH eigenvalues, 8 digits.

## Package notes

They are ordered by how much they cost. SLHQS = SLHQuantumSystems, BB = Breadboard.

1. **SLHQS: symbolic `feedbackreduce` of a self-loop takes minutes or never finishes.** I needed to close
   the Fano port onto the loop optics with symbolic r, √(1−r²), √ηex and cos φ + i sin φ (or exp(iφ)). The SLH
   `feedbackreduce` was killed after 290 s, inside `simplify(A.H + Hprime)` (slh.jl:225 → SQA
   `simplify_prefactor` → SymbolicUtils `simplify_fractions`). The `QuantumStateSpace`-level
   `feedbackreduce` of the same loop was killed after 7 min, in `expandsimplify` (abcd.jl:275, :612).
   Workarounds:
   - I rewrote the optics with independent polynomial symbols (r, t, e, ẽ, c, s) (slhmodels.jl:76). The SLH
     reduce then took 6.8 s, but `QuantumStateSpace` of the result was still running after 11 min.
   - I made the loop optics numeric, from Breadboard, at each (r, ηex, φ) (model.jl:115). One reduce plus
     `QuantumStateSpace` then takes about 80 ms.

   The loops without prompt recirculation (S_xy = 0: the double-sided and giant-atom loops) are fast.
   What would remove the problem: an option to skip `simplify` in `feedbackreduce`, or a numeric-coefficient fast path, or
   a lazy series/feedback representation simplified once at the end.
2. **SLHQS: there are no thermal inputs and no covariance or steady-state functions.** n_fin needs
   A V + V Aᵀ + B N Bᵀ = 0 with N set per input port. I wrote `nfin_ss` (slhmodels.jl:183) using
   ControlSystemsBase `lyap`, and I find the thermal port by name prefix. A per-port input-noise specification
   (occupation, squeezing) and `steady_state_covariance(qss, noise)` would remove this.
3. **SLHQS: there is no Brownian (non-Lindblad) damping.** The paper's ṗ = −γm p + noise cannot be written as an
   SLH L. I used a Lindblad bath and measured the difference (2e−2 for Fig. 3, 1.6e−4 for Fig. 5). An
   optional "quantum Brownian motion" element that adds the drift and diffusion directly would match the
   literature.
4. **SLHQS: there are no coherent drives or mean fields.** `L` with a constant term is rejected (abcd.jl, the
   "coherent drive" errors), so the linearization point must be computed outside. I used the DC response
   of the optical block to a pump on port R (model.jl:128). This matches Eq. (13) to 7.5e−14, but it is boilerplate.
   A displacement/drive input and a `mean_field(qss, drives)` would help.
5. **SLHQS: parameter sweeps.** After warm-up, `substitute(qss, dict)` costs 2 ms per point. It cost 0.78 s on the first call.
   `build_function` on A and B costs 24 µs per point, and a 6×6 `lyap` costs 5 µs. Every 2D map here
   (10⁴ points) takes under 1 s compiled. For compiling, I had to strip the Complex{Num} entries to their real parts first
   (`realABCD`, slhmodels.jl:146). The compiled functions return ComplexF64 matrices, which `tofloat`
   (slhmodels.jl:173) checks and converts. A `compile(qss, params)` that returns real numeric A, B, C, D in
   the quadrature basis would remove all of this.
6. **SLHQS: `parameters(qss)` problems (abcd.jl:120).**
   - It lists subspace parameters (`fano_a_L`, `fano_m_m`) that appear in no matrix, so the list cannot be passed
     to `build_function` or used as a sweep vector unchanged.
   - It threw `InexactError: Num(...)` for the physical loop with Breadboard optics at r = 0, φ = π. There a
     Complex{Num} entry has an imaginary part of round-off size (−9.5e−17 κ1), and the `vcat` into a Vector{Num} fails.
     I did not find a smaller reproducer.

   Workaround: `allvars` (slhmodels.jl:155).
7. **SLHQS: numeric complex S gives unsimplified quadrature matrices.** With S = [cis(0.3)] in a cascade, A
   entries come out as `imag((1.955 + 0.0im)sqrt(cav_κ))^2 …` rather than reduced expressions. The
   numbers are right. Separately, `cos(φ)^2 + sin(φ)^2` is not simplified in the double-sided A (cosmetic), and
   `exp(im*φ)` prints as `exp(0)*(cos φ + i sin φ)`.
8. **BB: the diagram renderer.** `render(SSFB, …)` worked but drew the loop with crossing wires and no labels, and
   a layout warning appeared ("cycle does not close at SSFB.LBS"). I left it as is.
9. **What worked well.**
   - SLH concatenation made the dissipative coupling κ1f and the cascaded, asymmetric coupling G′ of
     Appendix D come out automatically, and both were verified.
   - Complex parameters survive promotion, and modes absent from H (f, m) are fine.
   - S = −I reproduces the Gardiner sign convention.
   - Breadboard's `@model` with circulators gave a unitary 6-port loop optics matrix in 3 s, with a loop
     delay available for checking the Markov limit. Its numeric S plugs straight into `SLH` as a scattering
     component.
   - The giant-atom vs physical-loop comparison, which found the paper's first-order truncation, took
     minutes once the network was in SLH form.
