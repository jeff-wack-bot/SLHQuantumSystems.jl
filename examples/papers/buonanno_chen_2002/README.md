# Buonanno & Chen 2002: signal-recycled interferometers as optical springs

A. Buonanno and Y. Chen, "Signal recycled laser-interferometer gravitational-wave detectors as
optical springs", Phys. Rev. D 65, 042001 (2002).

Run: `julia --project=examples/papers examples/papers/buonanno_chen_2002/model.jl` (about 5 min; 90 s of it is the symbolic
`QuantumStateSpace`). Files:

- `slh_model.jl`: the SLHQuantumSystems (SLHQS) model and helpers.
- `breadboard_model.jl`: the Breadboard delay-network model.
- `closedforms.jl`: the paper's closed forms, and the Buonanno & Chen 2001 noise formula, for checks.
- `model.jl`: prints the model and checks, and makes the figures.

## System

The paper reduces a signal-recycled (SR) Michelson with Fabry-Perot arms to three parts
(Sec. III): the antisymmetric mode of the four arm mirrors, `x = (x_n1 − x_n2) − (x_e1 − x_e2)`,
a free mass of reduced mass m/4 (Eqs. 3.9–3.11); the differential optical mode of the arms;
and the SR cavity (SRC) and SR mirror, which feed the dark-port light back into the arms.
The paper treats the arm as a single mode (arm phase `2β = 2 arctan(Ω/γ)`), neglects the
sideband phase in the short SRC (`Ωl/c`, after Eq. 3.14), and uses the quasi-static force
(footnote 13). The SLHQS model makes exactly these approximations.

SLH components (`slh_model.jl:12-37`):

- `arm`: subspaces `cav` (optical, Fock) and `tm` (mechanical, `PhaseSpace`, mass `tm_m = m/4`).
  `S = diag(−1, 1)`, `L = [√(2γ) a, √λ (x/x0 + i x0 p)]`,
  `H/ħ = ħ p²/(2 tm_m) − g x (a + a†)` (H in rad/s, `x` in m, `p` in 1/m, `[x, p] = i`).
  `S = −1` makes the arm reflectivity `+1` on resonance, `e^{2iβ}` in Eq. (3.12). The second
  channel damps `x` and `p` at rate λ; it is zero except for Fig. 10.
- `src`: the SRC and SR mirror as one static two-port, inputs `(a, d)` (outside, from the arm),
  outputs `(c, b)` (to the arm, outside):
  `c = e^{iφ}(τ a + ρ e^{iφ} d)`, `b = τ e^{iφ} d − ρ a`, from Eqs. (3.13)–(3.16).
- `feedbackreduce(concatenate("ifo", arm, src), "arm_out" => "src_d", "src_c" => "arm_in")`.

The reduced system has ports `src_a → src_b` (dark port) and `arm_dampin → arm_dampout`.
With `τ² + ρ² = 1` and `D = 1 + 2ρ cos 2φ + ρ²`, it is a single detuned mode:

    H/ħ = Δ a†a + ħ p²/(2 m/4) − g x (a + a†),   Δ = −2ργ sin 2φ / D
    L   = [ √λ (x/x0 + i x0 p),  √κ e^{iθ} a ],   κ = 2γ (1 − ρ²) / D
    S   = diag(1, e^{iψ})

so the "signal-recycled mode" has the poles Ω± of Eq. (3.21): `κ/2 = −Im Ω±`, `Δ = −Re Ω+`.
The script reads `κ/2 = 156.980311 s⁻¹` and `Δ = −1200.985787 s⁻¹` from the numeric A matrix at
ρ = 0.9, φ = π/2 − 0.47 and prints Eq. (3.21) beside them; they agree to all printed digits. The
printed symbolic S, L, H are long (see Package notes): the package does not know `τ² + ρ² = 1` or
`cφ² + sφ² = 1`.

The carrier is resonant in the arms and does not enter the SRC (it leaves by the bright port),
so the arm carrier amplitude is real and the linearized coupling is `g x (a + a†)`. The
detuning acts on the signal sidebands only, through the phase φ. The coupling is

    g² = I0 ω0 / (2ħ L² γ),

from `g = (ω0/L)√N/√2` with `N = P_arm (2L/c)/(ħω0)` photons per arm and `P_arm = 2 I0/T`. The
`1/√2` is the projection of each arm's motion on the differential mode. At I0 = I_SQL,
`g = 3.35×10²¹ s⁻¹ m⁻¹`.

Parameters (`closedforms.jl:8-18`): m = 40 kg per mirror, L = 4 km, T = 0.033 (Sec. IV C),
λ = 1.064 μm, so γ = Tc/4L = 618.3 s⁻¹ (paper: 619 s⁻¹) and
`I_SQL = m L² γ⁴ /(4 ω0) = 1.32×10⁴ W` (paper: "≃ 10⁴ W"). ρ, φ, I0 per figure.

Conventions. The paper uses `e^{−iΩt}`. SLHQS and Breadboard evaluate at `s = iω` (`e^{iωt}`), so
each package response is the complex conjugate of the paper's at Ω = ω, and a state-space
eigenvalue s is the resonance `Ω = i s`. The dark-port quadratures `(a1, a2)`, `(b1, b2)` are the
SLHQS `(x, p)` quadratures of ports `src_a`, `src_b`. The homodyne output is
`Z_ζ = b1 sin ζ + b2 cos ζ` (Eq. 3.2). Spectral densities are single-sided, with vacuum density 1
per quadrature, as in KLMTV.

## Input–output relations

`QuantumStateSpace(slh)` gives a 4-state system: states `cav_x, cav_p, tm_x, tm_p`, inputs and
outputs `dampin_{x,p}`, `src_a_{x,p}` → `src_b_{x,p}`. The script prints the numeric ABCD at
ρ = 0.9, φ = π/2 − 0.47, I0 = I_SQL. The drift's cavity block is `[−κ/2 Δ; −Δ −κ/2]`,
`cav_x` drives `tm_p` (radiation pressure) and `tm_x` drives `cav_p` (phase modulation), both
with `√2 g`.

The paper's I/O relations are compared as follows (residuals over 5 Hz–5 kHz, relative unless
stated):

| Paper | From the state space | Residual |
|---|---|---|
| Eqs. (3.17)–(3.18), mirrors fixed: `b = M(Ω) a` | `T["src_b", "src_a"]` at I0 = 0 | 2.6×10⁻¹⁵ (absolute) |
| Eq. (3.26), `R_FF` (`K = −R_FF`) | `R_FF = 1/R_xx − 1/χ`, `χ = T[:tm_x, :tm_p]/ħ` | 2.4×10⁻⁸ |
| Eqs. (3.27)–(3.29), `R_ZζF` for ζ = 0, π/2 | `(T[Z_ζ, :tm_p]/ħ)/χ` | 1.3×10⁻¹² |
| Eq. (4.4): S_h of `Z_ζ`, with (3.17), (3.18), (3.22) | `strain_noise` (`slh_model.jl:69`) | 2.5×10⁻¹² (ζ = 0, 1, π/2) |
| Eq. (4.7): resonances, quartic | `eigvals(A)`, Ω = i s | 6.7×10⁻¹⁴ γ (180 points, φ ∈ (0, π), I0/I_SQL = 0.01, 0.3, 1) |
| Eqs. (5.18), (5.20): resonances with servo | `eigvals(A)` with λ = 0.05γ | 3.7×10⁻¹⁵ γ |

`R_FF` is obtained by subtracting `1/χ` from `1/R_xx`, which loses about 4 digits to
cancellation; the other rows do not subtract. The force enters as the state input `:tm_p`
(a kick to `d(tm_p)/dt = F/ħ`), and the GW signal as `G = (m/4) Ω² L h` on the same input.

## Figures

| Paper figure | File | Status |
|---|---|---|
| Fig. 1, 2, 3, 4, 6, 9 | – | Schematics, not reproduced. `figures/diagram_breadboard.png` is Breadboard's drawing of the delay model (SRM, ITM, ETM). |
| Fig. 5, R_FF amplitude and phase | `figures/fig5_RFF.png` | Reproduced |
| Fig. 7, resonance shift with power | `figures/fig7_resonance_shift.png` | Reproduced |
| Fig. 8, instability growth vs φ | `figures/fig8_instability.png` | Reproduced, both panels |
| Fig. 10, damped test mass | `figures/fig10_damped.png` | Reproduced |
| (none) noise vs SQL | `figures/extra_noise_vs_SQL.png` | Extra, see below |
| (none) delays vs single mode | `figures/check_delay_vs_single_mode.png` | Extra check |

**Fig. 5** (ρ = 0.9, φ = π/2 − 0.47). The paper's axis label is "log|R_FF|", but its curve falls by
about 5.3 between the peak and 1.3 kHz; ln of the computed ratio is 5.15 and log₁₀ would be 2.24.
So the paper's log is natural, and the reproduction uses ln. Peak at 189.6 Hz;
`ln(peak / R_FF(5 Hz)) = 1.36` (paper, read off the plot: ≈ 1.3, from −2.05 to −0.75). The
amplitude is in arbitrary units, as in the paper; the peak is placed at −0.75. The phase goes
from −180° to 0°, through −90° at 192.9 Hz, as in the paper.

**Fig. 7** (ρ = 0.9, I0 from 10⁻⁶ I_SQL to I_SQL). At I_SQL: for φ = π/2 − 0.47 the mechanical
resonances end at f = ±75.1 + 5.3i Hz and the optical ones at ±176.7 − 30.3i Hz; for
φ = π/2 + 0.47 the mechanical ones run up and down the imaginary axis to +64.0i and −68.8i Hz,
and the optical ones end at ±202.1 − 22.6i Hz. The paper's plot has the same shape and end
points to within the reading accuracy (about ±5 Hz). The black dots are the roots of
Eq. (4.7) at I_SQL.

**Fig. 8** (I0 = I_SQL). Left (ρ = 0.9): the optical pair has equal imaginary parts at every φ,
and the mechanical pair has equal ones for φ < π/2 and opposite ones for φ > π/2, as in the
paper, with the same extremes (+0.51γ near φ = 0.55; +0.77γ and −0.82γ near φ = 2.5). Right: at φ = 1.0
the mechanical growth rate is Im Ω/γ = 0.193, 0.169, 0.148, 0.132 for ρ = 0.8, 0.9, 0.95, 0.98;
the paper's curves start at about 0.19, 0.165, 0.145, 0.13. The paper's "largest growth rate
≃ 0.2γ ≃ 124 s⁻¹" corresponds to 0.193γ = 119 s⁻¹ here. Resonances are labelled optical or
mechanical by following each root from I0 = 10⁻⁶ I_SQL (`model.jl:111`). Within about 0.02 rad
of φ = π, where Ω± approach 0, the labels swap and the left panel has a step at the right edge.

**Fig. 10** (ρ = 0.9, φ = π/2 − 0.47, λ = 0.05γ). The servo of Sec. V makes the mechanical
susceptibility `R^C_xx = −4/(m(Ω + iλ)²)` (Eq. 5.20). In SLH this is the second channel of `arm`,
`L = √λ (x/x0 + i x0 p)`, which damps both `x` and `p` at rate λ and gives the same double pole
at Ω = −iλ. The resonances then are those of the paper's controlled system, the roots of
`1 − R^C_xx R_FF = 0` (residual above). At I_SQL the mechanical pair moves from
±75.1 + 5.35i Hz to ±75.8 − 0.45i Hz, so it is stable; it starts at −λ/2π = −4.9i Hz. The paper's
dashed curve ends slightly below the axis at about ±75 Hz; same picture. This reproduces the
dynamics only. The extra channel adds its own vacuum noise, whereas the paper's servo feeds back
the measured output and leaves the noise unchanged (Sec. V A); the SLH model does not represent
that measurement-based feedback.

**Extra: noise vs SQL.** This paper has no noise curve (its noise curves are in Buonanno & Chen
2001, PRD 64, 042006). `extra_noise_vs_SQL.png` shows √S_h from SLHQS for ρ = 0.9,
φ = π/2 − 0.47, I0 = I_SQL and ζ = π/2, π/2 − 0.47, 0, the conventional interferometer (ρ = 0, φ = 0)
at the same power, and the SQL `h_SQL² = 8ħ/(mΩ²L²)`. Black dots: the 2001 closed form (lossless,
`closedforms.jl:75-87`). The two valleys sit at the mechanical (≈ 75 Hz) and optical (≈ 180 Hz)
resonances and go below the SQL; the conventional curve touches the SQL at f = γ/2π = 98 Hz, as it
should at I_SQL.

## Verification

1. Paper closed forms (table above): Eqs. (3.17)–(3.18), (3.26)–(3.29), (4.4), (4.7), (5.18)/(5.20)
   are reconstructed in `closedforms.jl` and agree with the SLHQS state space to 10⁻⁸–10⁻¹⁵.
2. A second, independent noise formula: the lossless input–output relation of Buonanno & Chen
   2001 (`Sh_BC2001`) agrees with the SLHQS noise to 2.5×10⁻¹² for ζ = 0, 1, π/2, and with the
   noise built from this paper's susceptibilities (`Sh_paper`) to the same level.
3. The delays, with Breadboard (`breadboard_model.jl`). A 4 km Fabry-Perot arm (ITM T = 0.033,
   ETM T = 10⁻⁶), a 10 m SRC detuned by θ = φ, and the SR mirror. Breadboard has no mechanics,
   so the mirror motion is injected as a phase-quadrature field through the ETM and the force is
   read from the amplitude quadrature the ETM transmits: `R_FF = 4 P_arm ω0 G_qp /(c² T_ETM)`
   (`breadboard_model.jl:33-44`, derivation in the comments). Against the single-mode closed
   form (3.26), at I0 = I_SQL, ρ = 0.9, φ = π/2 − 0.47:
   - `|R_FF|` ratio (delays / single mode): 0.967 at 10 Hz, 0.957 at 100 Hz, 0.961 at 190 Hz
     (phase −7°), 1.003 at 1 kHz, 1.061 at 5 kHz. With a 1 cm SRC instead of 10 m: 0.967, 0.962,
     1.061, so the arm, not the SRC, causes the difference. The exact arm pole is
     `−c ln(1−T)/4L = 628.8 s⁻¹` against γ = 618.3 s⁻¹, and the exact arm power is 0.983 of
     `2I0/T`; these O(T) terms account for the low-frequency 3%.
   - Resonances with delays (secant on `Ω² + (4/m) R_FF(Ω) = 0`, from Breadboard evaluated at
     complex s): mechanical ±73.48 + 4.89i Hz (single mode ±75.09 + 5.35i), optical
     ±180.72 − 30.29i Hz (single mode ±176.69 − 30.33i).
   - Dark-port reflection with fixed mirrors: entries differ by at most 2×10⁻⁴ at 10 Hz,
     5×10⁻³ at 100 Hz and 1×10⁻³ above 1 kHz, but up to 0.12 near the optical resonance
     (190 Hz), where a 4 Hz shift of a 30 Hz-wide resonance matters.

   So the single-mode approximation is good to a few percent for LIGO-II parameters, as
   footnote 13 of the paper expects; it moves the mechanical resonance by 1.6 Hz and its growth
   rate by 9%.

## Package notes

Ordered by cost to this model.

### SLHQuantumSystems

1. **Symbolic reduction cost and expression size.** The first version chained four SLH
   components (arm, SRC phase `cos φ + i sin φ`, SR mirror, SRC phase) and four
   `feedbackreduce` calls. After `concatenate` (7.7 s) the reductions had not finished after
   4 minutes and were stopped (which of the four was slow was not checked). Merging the SRC
   and mirror into one hand-derived two-port (`slh_model.jl:33`) and using plain symbols
   `cφ, sφ, τ` instead of `cos φ, sin φ, √(1−ρ²)` brought it to 36 s for two reductions, then
   88–92 s for the symbolic `QuantumStateSpace`. Each `feedbackreduce` simplifies the whole
   H (`slh.jl:225`), and the state-space builder runs `expandsimplify` on every entry
   (`abcd.jl:515-520`, `abcd.jl:612`). The printed S, L, H are pages long: the package does not
   know `τ² + ρ² = 1` or `cφ² + sφ² = 1`, and the reduced detuning appears as a 5-term rational
   function instead of `−2ργ sin 2φ / D`. What would help: a way to declare such relations (or a
   unit-modulus phase parameter), and an option to skip simplification and reduce numerically.
   After the one symbolic build, `substitute` takes 1.2–1.6 s the first time and 2 ms after,
   which made the sweeps (36 000 substitutions for Fig. 8) cheap.
2. **No optics components.** `componentlibrary.jl` has `cavity` and `squeezing_cavity` only. The
   arm with S = −1 and radiation pressure, the SRC phase, the SR mirror and the damping channel
   were written by hand (`slh_model.jl:12-37`). A mirror/beam splitter, phase shifter,
   free mass and a "cavity with a movable mirror" component would have covered all of them. The
   arm-reflectivity sign (S = −1 for `e^{2iβ} → +1`) is the kind of convention a component
   would fix once.
3. **No carrier or linearization step.** g ∝ √I0 is computed by hand from the arm power
   (`slh_model.jl:39-45`). The linear state space cannot take a drive: a constant term in L is an
   error (`abcd.jl:485-490`). Here the carrier is resonant in the arm and absent from the SRC, so
   its amplitude is real and the detuning acts on the sidebands only, as a phase in a static
   two-port. A detuned carrier (e.g. an optical spring from a detuned arm) would need the complex
   steady-state amplitude computed outside the package, and the coupling written as
   `x(α* a + α a†)`. A "carrier solve + linearize" step, with the power as a parameter, would
   remove this.
4. **Readout angle and noise are manual.** There is no homodyne output or quadrature rotation on
   an output port, and no noise-spectrum function. `Z_ζ = b1 sin ζ + b2 cos ζ` is built by
   combining transfer-function rows (`slh_model.jl:69-73`), the spectral density by summing
   `|T|²` over the vacuum inputs, and the strain referral through the state input `:tm_p` with
   the `1/ħ` from `d(tm_p)/dt = F/ħ`. `R_FF`, `R_ZF` and χ come from the same trick
   (`slh_model.jl:60-66`). A `homodyne(qss, port, ζ)` output and `noise_psd(T, out; inputs)` would
   cover it. Working well: states as inputs, which give the closed-loop susceptibility directly.
5. **Fourier sign convention.** `transfer_function` evaluates at `s = iω` (`fresponse.jl:73`). The
   paper uses `e^{−iΩt}`, so every response is conjugated (`slh_model.jl:62`, `model.jl:67`,
   `model.jl:251`) and every eigenvalue mapped by `Ω = i s` (`slh_model.jl:55`). Not a bug, but
   an option for the physics convention, or a note in the docstring, would prevent sign slips
   in Im Ω (stability) plots.
6. **Measurement-based feedback is outside SLH.** The servo of Sec. V feeds the measured output
   through a filter `K_C` back onto the mirror. The dynamics were reproduced with a dissipative
   channel that has the same poles (`slh_model.jl:27`), but its noise differs from the paper's
   servo. The paper's `K_C` (Eq. 5.21) is improper (cubic over linear), so it could not be closed
   as a ControlSystems loop on the `QuantumStateSpace` either. A classical feedback port
   (output quadrature → filter → force) would be needed for the controlled noise.
7. **`parameters(qss)` lists parameters that are not in the matrices.** It includes the subspace
   parameters `arm_cav_L` and `arm_tm_m` (`abcd.jl:118`, documented). `arm_cav_L` appears
   nowhere in ABCD, so a substitution dict built from `parameters(qss)` needs a filter
   (`slh_model.jl:50`). Minor.
8. Worked well: `feedbackreduce` closed the instantaneous loop arm ↔ SRC (through S = −1) exactly;
   the reduced mode's κ and Δ match Eq. (3.21) to all printed digits, and all the closed forms
   agree to 10⁻¹²–10⁻¹⁵. Name-indexed transfer functions (`T["src_b_x", :arm_tm_p]`) made the
   force, signal and noise bookkeeping short.

### Breadboard

1. **No radiation pressure or mechanics.** The optical spring needs both the motion → field and
   field → force couplings. They were imitated by injecting a phase-quadrature field through
   a T = 10⁻⁶ end mirror and reading the transmitted amplitude quadrature, with a hand-derived
   calibration `4 P_arm ω0 /(c² T_ETM)` (`breadboard_model.jl:33-44`). It works because the
   response is linear, but the calibration and the differential-mode factors are easy to get
   wrong. A mirror with a displacement input and a force output (two extra signal ports),
   and a carrier-power solve to set them, would make this direct.
2. **No bridge to SLHQS.** The delay network and the SLHQS mass cannot be combined: Breadboard's
   `pade` returns a ControlSystems `StateSpace` without port names
   (`transformations/rationalize.jl:52`), not an SLH or `QuantumStateSpace`. The coupled
   resonances with delays were found by a hand-written secant iteration
   (`breadboard_model.jl:51-62`) on `Ω² + (4/m) R_FF(Ω)`.
3. **Convention differences from the paper.** `linearspace` documents `θ = −ω0 L/c`
   (`models/LinearSpace.jl:18`): its complex amplitudes use `e^{+iωt}`. The paper's SRC phase is
   `φ = ω0 l/c` with `e^{−iωt}`. The quadrature matrices agree with θ = +φ and `(q, p) = (a1, a2)`
   (`breadboard_model.jl:25-30`); checked against Eqs. (3.17)–(3.18) at 10 Hz (2×10⁻⁴). The
   homodyne helper `lo_vector(F, φ) = cos φ q + sin φ p` (`fields.jl:201`) is the paper's ζ with
   `φ = π/2 − ζ` (not used here).
4. Worked well: the `@model` file for the SR arm was 8 lines; nested overrides
   (`"ARM" => Dict("ITM" => Dict("T" => …))`) work and unknown keys raise a clear `DeclError`
   naming the declared parameters; `sys(s)` evaluates at complex s, which allowed the resonance
   search; the two-photon field `OpticalField{(2,)}` gave the quadrature matrices directly;
   `render` drew the layout in 3 s (no port or field labels).
