# McCuller et al. 2021: LIGO's quantum response to squeezed states

L. McCuller et al., Phys. Rev. D 104, 062006 (2021). The paper models LIGO's quantum noise with
injected squeezing using three frequency-dependent metrics: the efficiency η(Ω), the squeezing
angle θ(Ω) and the dephasing Ξ(Ω), plus the noise gain Γ(Ω). It fits them to O3 data from
Livingston (LLO) and Hanford (LHO). It explains the high-frequency loss with transverse mode
mismatch.

Run `julia --project=examples/papers examples/papers/mcculler_2021/model.jl` (about 2 minutes). The
output of the last run is in `model_output.txt`.

Files: `params.jl` (Table I and the parameter mapping), `slh_model.jl` (SLHQS systems),
`metrics.jl` (the paper's metrics, closed forms and the two-mode mismatch model, plain Julia),
`breadboard_check.jl` (Breadboard DRFPMI), `model.jl` (checks and figures).

## System

**Squeezer.** `squeezing_cavity("sqz")`: H = (i/2)ϵ(a†² − a²), L = √κ a. The OPO linewidth is not
in the paper; κ/2π = 5 MHz is used, so the squeezing is flat in band. ϵ = yκ/2, where y is the
normalized gain from the injected anti-squeezing e^{2r} through Eq. (3): y = 0.507 for LLO
(9.7 dB) and 0.463 for LHO (8.7 dB).

**Squeezing angle.** A phase shifter, S = e^{iφ}, with no modes.

**Losses.** Beamsplitters with S = [√η √(1−η); −√(1−η) √η] and no modes: injection (ηI) and
readout (ηO). The paper fits only Λ_IO = 1 − ηIηO (31% LLO, 34% LHO). ηO = 0.72 is inferred from
the level of the Fig. 2A shot-noise curve (see Figures). The rest of the loss goes to ηI
(0.958 LLO, 0.917 LHO).

**Interferometer.** The differential mode is a coupled cavity: `arm` (a) and `src` (b) optical
modes, plus the DARM coordinate ΔL = Lx − Ly as a free mass `tm` on a PhaseSpace:

    H = Δs b†b + i g (a†b − b†a) + p²/2 − Gx x (a + a†)
    L = [√κs b, √κla a, √κls b]     ports: srm, larm (arm loss), lsrc (SRC loss)
    S = 1 (3×3)

Mapping to Table I (`params.jl`, `slh_values`):
- κs = 2(γA + γS) and g = √(γAγS). This puts the lossless poles at γA and γS, so the SRM
  reflection equals Eq. (64) exactly when losses and detuning are zero (residual 2e-15).
- Δs is set so that the arm detuning it induces, g²Δs/(κs/2)², equals δA (−32.3 Hz LLO,
  −37.3 Hz LHO). This gives Δs/2π = +5.8 kHz for LLO; Eq. (63) with ΔLs = −1.02 nm gives 5.2 kHz.
  The sign was fixed by the sign of the detuning dip of θ (Section 4 of the output).
- κla = cΛa/(2La) with Λa = 80 ppm. κls = cΛs/(2Ls) with Λs = 1000 ppm. Table I gives only
  "≲ 3000 ppm" for Λs, so 1000 ppm is an assumption.
- The mass is μ = m/4, the reduced mass of ΔL for four test masses of 39.9 kg. The coupling to
  ΔL is G/√2, with G = (ω0/La)√n̄ and n̄ = 2PA·La/(cħω0). With these, Eq. (14)'s
  Ωsql² = 16kPA/(mLaγA) holds exactly. PA is taken from Table I's Ωsql: 205 kW for LLO, against
  200 ± 10 kW in Table I, and 154 kW for LHO, against 190 ± 10 kW. Table I's LHO Ωsql and PA
  are not consistent with Eq. (14).
- x is in units of x0 = √(ħ/(μ · 1 rad/s)), so the kinetic term is p²/2 and Gx = (G/√2)x0
  (see Package notes, item 1).
- The quadratures are x = (a+a†)/√2 = q (amplitude) and p (phase). The coupling i g(a†b − b†a),
  rather than g(a†b + b†a), keeps the arm quadratures aligned with the output quadratures.
  Radiation pressure then appears in H_pq, as in Eq. (44).

**Composition.** `concatenate("ligo", sqz, ps, inj, ifo, ro)`, then `feedbackreduce` with
sqz_out→ps_in, ps_out→inj_in1, inj_out1→ifo_srm and ifo_srm→ro_in1. The readout row of L becomes

    L_ro_out1 = √ηO √ηI √κ e^{iφ} a_sqz + √ηO √κs b

**Readout.** v(ζ) = [sin ζ, cos ζ] on (q, p), as in Eq. (28). The paper's sign of ζ is mapped
to −ζ on the SLHQS outputs (see Input–output relations).

**Mode mismatch** is multimode and is not in the SLHQS model. It is added in plain Julia
(`metrics.jl`, `twomode_row`) with the two-transverse-mode model of Eqs. (71)–(75)/(F2), on
4×4 quadrature matrices. LG0 reflects with the SLHQS H_R(Ω). LG1 reflects promptly
(r_hom = 1). U(Υ, ψ) follows Eq. (E2). The paper fixes ΥO (2%, 4%) and the fitted ΥR (12%, 35%),
but neither ΥI nor ψR. ψR = π is assumed, and ΥI is then solved from Eq. (81): 1.41% for LLO,
5.17% for LHO. The fitted Λ_IO is taken to include ΥO (see Figures, Fig. 3).

## Input–output relations

SLHQS gives the ABCD form in the quadrature basis, printed in Section 2 of the output. States are
(arm_x, arm_p, src_x, src_p, tm_x, tm_p):

    A = [ -κla/2   0       g            0           0     0
           0      -κla/2   0            g           √2Gx  0
          -g       0      -(κls+κs)/2   Δs          0     0
           0      -g      -Δs          -(κls+κs)/2  0     0
           0       0       0            0           0     1
           √2Gx    0       0            0           0     0 ]
    B = -[√κla on the arm rows from larm; √κs, √κls on the src rows from srm, lsrc]
    C = Bᵀ with the sign flipped, D = I

Comparison with the paper (lossless and undetuned unless stated; 10 Hz – 5 kHz):
- H_qq = H_pp against r₂ of Eq. (64): max |Δ| = 2.1e-15. H_qp = 0 to 6e-16, as in Eq. (44).
- H_pq against K of Eq. (14): the magnitude agrees to 0.56%. The phase differs by 2·atan(Ω/γS)
  (7.15° at 5 kHz), because the SRC pole is not in Eq. (14). Against the exact two-pole form
  K₁₄(1 + γA/γS)(γS/(γS+iΩ))², the residual is 7.9e-10.
- Γ against Eq. (46) and θ against Eq. (47) (Section 3): θ matches Eq. (47) to 1e-14 rad, with
  the same ζ. Γ matches Eq. (46) only with ζ → −ζ (1.1% with Eq. 14's K, 6e-14 with the two-pole
  K). Eqs. (46) and (47) follow from Eq. (45) with opposite signs of Re(K r*), so they disagree on
  the sign of ζ. Eqs. (48)–(49) and the text ("ζ = −13° … reduced by about 23%") agree with
  the Eq. (46) sign. The model therefore maps the paper's ζ to −ζ (`ZSIGN`), which gives
  Γ(40 Hz) = 1.140 for ζ = −13° against 1.461 for ζ = 0, a 22% reduction.
- With the detuning and no radiation pressure, θ(Ω) − θ(3 kHz) matches the δA term of Eq. (67)
  to 0.11°. The SRC detuning also adds an optical spring: |H_pq(10 Hz)| is 18.0, against 10.9
  undetuned.
- Eq. (37) as printed has 4Re{m_q m_p*} without a square. `mvec_metrics` uses
  Ξ = Σ₋²/(|m_q|²+|m_p|²) from Eq. (A7).

## Figures

The data points cannot be reproduced. The figures show the model curves with the paper's
parameters and the φ_k from the legends.

- **Fig. 3** (`figures/fig3_Qk_loss_angle.png`): reproduced (theory curves).
  - Squeezing angle, LLO: θ(30 Hz) = 49.0° at ζ = −13° and 42.0° at ζ = 0. The paper's curves
    read ≈46° and ≈39°. The minimum is −5.9° at 212 Hz, against ≈−6.5° near 230 Hz in the paper.
  - Squeezing angle, LHO: θ(40 Hz) = 16.0°, against ≈20° in the paper. The minimum is −8.7° at
    181 Hz, against ≈−7° near 150 Hz.
  - Loss, two-mode model: 31.7% → 39.8% for LLO and 35.5% → 57.2% for LHO, from 100 Hz to 3 kHz.
    The paper's curves read ≈31.5% → 39% and ≈35% → 56%.
  - Loss, Eq. (84) as printed (with ΥO added) starts at 32.4% and 36.6%, above the paper's
    plotted fit lines. Without ΥO it gives 31% → 39.3% and 34% → 57%, matching the plotted lines.
    The figure therefore plots Eq. (84) without ΥO, and Λ_IO is taken to include ΥO.
  - The single-mode SLHQS model, with interferometer losses only, rises by just 0.5%. All of the
    frequency dependence comes from the mismatch.
  - Top panel: the paper's lines are per-frequency fits of η_k and θ_k, not the model. This
    figure plots the model η, θ with the legend's φ_k. At 3 kHz, φ = −3.9° gives −3.1 dB
    (paper ≈ −3.4 dB) and φ = −69.2° gives 7.2 dB (paper ≈ 7.8 dB).
  - Ξ from the mismatch peaks at 1.2e-5 for LLO and 2.1e-4 for LHO, so √Ξ = 3.4 mrad and 15 mrad.
    The paper gives 10–20 mrad for LHO and Ξ < 1e-3.
- **Fig. 2** (`figures/fig2_displacement_noise.png`): partly reproduced. Only the quantum noise
  is modelled; the measured spectra also contain classical noise.
  - Shot noise: 1.82e-20 m/√Hz at 30 Hz and 1.26e-19 at 2.98 kHz. Read off the paper's orange
    curve: 1.87e-20 and 1.25e-19. The level fixes ηO = 0.72. The shape, with a ratio of 6.7
    between the two frequencies, is independent of ηO and matches.
  - LLO φ = −3.9° at 2.98 kHz: 8.81e-20 m/√Hz, against ≈8.8e-20 read off the data. Quantum
    noise dominates there.
  - Eq. (15) as printed, ħc/(ηO La²|g|²kPA), is a strain PSD. It is 4× the PSD from SLHQS and
    from the standard formula ħLa(γA²+Ω²)/(4γA k PA ηO), which agree within 2% from 30 Hz to
    3 kHz. At 10 Hz the ratio is 0.62, because of the optical spring from the SRC detuning.
    With Eq. (15) the curve would be 2× higher than the paper's own orange curve.
- **Fig. 4** (`figures/fig4_HR_twophoton.png`): Fig. 4 is a schematic. This figure plots the
  entries of the two-photon H_R(Ω) that it collects: ideal (equal to Eqs. 14/64) and with
  detuning and losses. Detuning makes H_qp nonzero, 0.14 at 3 kHz. That is the γS-scaled
  rotation of Eq. (68), which the θ(3 kHz) = 0 convention removes.
- `figures/breadboard_vs_slhqs.png`: Breadboard DRFPMI against the SLHQS reduction (below).
- `figures/diagram_breadboard_FDS.png`: `render(FDS)`. It includes a filter cavity, which O3
  LIGO did not have. There are no labels.

## Verification

| check | residual |
|---|---|
| `squeezing_cavity` at y = 0.3, 0.6, 0.507, 0.463, against Eq. (3) e^{±2r} | < 1e-6 (relative) |
| H_qq against r₂ of Eq. (64), ideal | 2.1e-15 |
| H_pq against the exact two-pole K | 7.9e-10 (relative) |
| Γ, θ against Eqs. (46)/(47) with the ζ sign noted above, two-pole K | 6e-14, 1e-14 rad |
| θ(Ω) from detuning against Eq. (67) | 0.11° |
| N_ref from SLHQS (inj + ifo + ro) against ηOΓ + 1 − ηO | 9e-13 |
| N(φ) of the full SLHQS chain (OPO → … → readout) against \|m R(φ) S(r)\|² + losses | 1.2e-5 (relative; the finite OPO bandwidth) |
| Q_k of the full chain against ηS + 1 − η (Eq. 21) | < 0.001 dB (single-mode Ξ ≈ 1e-7) |
| Breadboard DRFPMI (delays) against SLHQS, undetuned, ≤ 5 kHz | max \|ΔH\| = 9.6e-3 |

The Breadboard residual peaks near γA. It comes from the Eq. (60)–(61) bandwidth approximations
used to set κs and g (γA/2π = 452.9 Hz, γS/2π = 77.4 kHz). It grows to 6e-2 at 30 kHz, near the
37.5 kHz arm FSR, where the single-mode reduction fails. With the SRC detuned by kΔLs, the
residual is 1.1e-2 up to 20 kHz. The best match uses Δs = +δS of Eq. (63) for φ_SRC = π/2 + kΔLs,
and an overall sign of −1.

## Package notes

### SLHQuantumSystems

What worked:
- The `squeezing_cavity` convention is correct. A = diag(ϵ − κ/2, −ϵ − κ/2), threshold at
  ϵ = κ/2, and Eq. (3) is reproduced to 1e-6. The factor-of-2 bug in older issue reports is not
  present in the current source.
- `concatenate` and `feedbackreduce` assembled the five-element cascade in 1.8 s.
- Systems with no modes (the loss beamsplitters, and a phase shifter whose S = cos φ + i sin φ
  is symbolic) composed without trouble.
- Lookup by name (`T["ro_out1_p", :ifo_tm_p]`) kept the code readable. The error for a
  missing name lists every available name. That is how I found that `:tm_p` becomes
  `:ifo_tm_p` in a composite.
- `QuantumStateSpace` took 5–7 s per system (3–4 modes) after the first build.

Friction:
1. **Physical units fail silently.** With the free mass in SI units (x in m,
   H = ħp²/(2μ) − (G/√2)x(a+a†)), A spans 1e-35 to 2.4e21. cond(A) = 2.3e56, and
   `transfer_function` returns K wrong by 534% without a warning (Section 11). In scaled units
   the same model gives 7.9e-10.
   - Workaround: nondimensionalize by hand (`params.jl`, `slh_values`: x0 = √(ħ/μ), Gx = (G/√2)x0)
     and convert back for the displacement calibration (`model.jl`, `site_model`, `sig`).
   - Would help: a free-mass component that takes a mass and a length scale and does this
     scaling, state balancing in `transfer_function`, or at least a warning on cond(A).
2. **Subspace parameters that nothing uses.** `MechanicalMode` declares a mass `tm_m` and
   `OpticalMode` a length `L` (`subspace.jl`, `parameter_suffixes`). `parameters()` lists them,
   but they do not enter H or L: the kinetic term must be written by hand. A strict "every
   parameter has a value" check must skip them (`slh_model.jl:64-67`).
   - Would help: use the mass in a built-in free-mass term, or do not list them.
3. **Substitution needs the variable objects.** Promoted parameters (`ifo_g`, `sqz_ϵ`) must be
   found as Symbolics variables. I wrote `subsby` (`slh_model.jl:57`), which matches on
   `string(p)`.
   - Would help: `substitute(qss, "ifo_g" => v, …)`.
4. **The component library is thin.** It has only `cavity` and `squeezing_cavity`
   (`componentlibrary.jl`). I wrote the loss beamsplitter, the phase shifter and the coupled
   cavity with a free mass (`slh_model.jl`).
   - Would help: library entries for a loss, a phase shifter or homodyne angle, a free or
     suspended mass with radiation pressure, and a coupled cavity.
5. **No noise-spectrum helper.** The readout quadrature (`readout`, `slh_model.jl:88`) and the
   sum of |T|² over every vacuum input (`noise`, `model.jl`) are written by hand. The metrics
   θ, η, Ξ, Γ are in `metrics.jl`.
   - Would help: `spectrum(T, port; angle, inputs=…)` with vacuum normalization, and an option
     to mark an input as squeezed or thermal.
6. **Sign conventions are undocumented.** With H = Δa†a and s = iω, the resonance is at
   ω = −Δ. The detuning sign (Section 4) and the readout-angle sign (Section 3) had to be found
   by comparing with closed forms. The choice of coupling phase decides whether the output
   quadratures are rotated by 90° relative to the arm.
   - Would help: a convention page with Fourier sign, quadrature definition and the vacuum PSD
     of a quadrature (1/2 two-sided).
7. **No transverse modes.** The two-mode mismatch is in plain Julia on 4×4 matrices
   (`metrics.jl`, `twomode_row`). It could also have been written as mode-free SLH beamsplitters
   between LG0 and LG1 ports with complex phases, plus a promptly reflecting LG1 port. I did not
   do that, because H_R per frequency was already at hand.
   - Would help: a multimode port type (vector of transverse modes) with mode-matching
     elements.

### Breadboard

What worked:
- `build_network(DRFPMI; overrides=…)` with nested Dicts, including `"θ"` on the SRC space,
  built in 3.2 s.
- The two-photon field `OpticalField{(2,)}` gave a detuned 2×2 H_R that agrees with SLHQS to
  1e-2 below 20 kHz.
- `render(FDS)` drew the layout in 5.3 s.

Friction:
1. **The default DRFPMI is not LIGO's configuration.** With θ = 0, the SRC is resonant for
   dark-port sidebands (signal recycling): r_AS goes from +1.0 at DC to −0.68 − 0.73i at 10 Hz.
   LIGO uses resonant sideband extraction, which needs θ_SRC = π/2 (`breadboard_check.jl`,
   `drfpmi`). The model file says only "loosely follow aLIGO".
   - Would help: a documented operating-point parameter (RSE/SR, detuning) in the DRFPMI model.
2. **No mechanics, no radiation pressure, no squeezer gain.** `SqueezingCavity` is a passive
   bowtie (`models/SqueezingCavity.jl`). Breadboard therefore gave only the optical H_R. The
   radiation pressure, the squeezer and the noise came from SLHQS. I could not attach the SLHQS
   free mass to the Breadboard network.
   - Would help: a way to embed an SLHQS state-space component (mirror motion) in a Breadboard
     network, or to export a Breadboard network as rational blocks for SLHQS.
3. **Losses only through transmissions.** Arm loss can be modelled only as ETM transmission, or
   by overriding r with a warning.
4. **Sign convention.** The mirror scatter is [r t; t −r] (`models/Mirror.jl`), so the dark-port
   reflection is −1 times SLHQS's. The sign is not documented.
5. **The renderer shows no labels**, and the drawing occupies a small part of the canvas.
