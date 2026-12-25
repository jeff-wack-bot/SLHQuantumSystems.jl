# Dania et al. 2025: coherent-scattering cooling of a levitated librator

L. Dania et al., "High-purity quantum optomechanics at room temperature", Nature Physics 21, 1603 (2025).

`model.jl` builds the linearized libration–cavity system as an SLH triple with SLHQuantumSystems
(SLHQS), takes its state space, and computes the steady-state phonon occupation (Lyapunov equation),
the purity, the free-space heterodyne spectrum (sideband asymmetry) and the libration spectrum. It
draws the theory curves of Figs. 2 and 3. Breadboard supplies the Fabry–Perot cavity lineshape in
Fig. 2a and a cavity diagram. Run time is about 4 min, mostly the master-equation check.

The paper's theory model and most of its parameters are in the Supplementary Information, which was
not available. The main text and figure captions were the only source. Parameters that are not in the
main text were inferred from numbers it quotes. Each is marked below. The curves are therefore a
reconstruction of the paper's model class, not of its exact curves.

## System

Frame rotating at the tweezer frequency ω_tw. Δ = ω_c − ω_tw, as in the paper (cavity above the
tweezer), so resolved-sideband cooling is at Δ = +Ω. This is the opposite sign to the usual
optomechanics convention (Δ = ω_L − ω_c).

Modes: the cavity fluctuation `cav_a` = d (around the elastic coherent amplitude α) and the libration
`lib_a` = b, both `FockSpace` (needed for the annihilation-creation basis used by the spectra).

    H = Δ d†d + Ω b†b + g (d + d†)(b + b†)

| port | L | input | physics |
|---|---|---|---|
| `cav` | √κ d | vacuum | cavity decay through the mirrors |
| `pn` | √Sφ (α* d + α d†) | vacuum | tweezer frequency noise φ̇, white near Ω |
| `fs` | √μ (b + b†)/√2, μ = 2Γ_BA | vacuum | free-space scattering (radiation-torque shot noise); the backward heterodyne detects a fraction η of this port |
| `gas` | √γ_g b | thermal, n_th | gas collisions |

S = I₄.

The `pn` port is how frequency noise enters. In the frame that follows the tweezer phase φ(t), the
coherent-scattering Hamiltonian gets the term −φ̇ a†a (both the elastic drive and the libration
coupling carry the tweezer phase). Linearized around α this is −φ̇(α* d + α d†). White φ̇ with
⟨φ̇(t)φ̇(t')⟩ = Sφ δ(t−t') averages to the Lindblad term D[√Sφ (α* d + α d†)], which is a Hermitian
L with vacuum input. The noise heating then scales as g²|α|² ∝ sin⁴(k y_eq), while γ_opt ∝ g² ∝
sin²(k y_eq): this is the competition behind Fig. 3a.

α is the steady state of the coherent-scattering drive E(a + a†) with E ∝ sin(k y_eq):
α = −iE/(iΔ + κ/2) (`model.jl:97`). It is computed outside SLHQS (see Package notes).

Parameters (`model.jl:72-140`):

| quantity | value | source |
|---|---|---|
| Ω/2π | 1.08 MHz | main text |
| κ/2π (FWHM) | 330 kHz | main text |
| Γ_BA/2π | 0.5 kHz | main text, fit value from Fig. 3a |
| T | 295 K, n_th = 5.7×10⁶ | room temperature |
| Sφ̇φ̇(Ω) at gain g = 1 | 0.01 Hz²/Hz → Sφ = 0.197 rad²/s two-sided | main text; read as one-sided PSD of φ̇/2π (assumption) |
| gas heating γ_g n_th / 2π | 10 Hz | **assumed** (not in main text; 2% of Γ_BA) |
| noise-eater suppression | Sφ(g) = Sφ(0)/(1 + 10 g)², 20.8 dB at g = 1 | **assumed** form; "up to ~20 dB" in main text |
| particle 1 (Fig. 2, Fig. 3a circles): γ_opt(antinode, Δ = Ω)/2π | 21.6 kHz (g₀/2π = 42.4 kHz) | **inferred**: n = 0.5 minimum at k y_eq = 0.1π |
| particle 1: \|α\|² at antinode, Δ = Ω | 2.35×10⁵ | **inferred**: the minimum of n(y_eq) is at 0.1π, so Γ_φ(0.1π) = Γ_BA + Γ_gas |
| particle 2 (Fig. 3, with noise eater): γ_opt(antinode)/2π | 15 kHz (g₀/2π = 35.3 kHz) | **inferred**: g = 1 data near the back-action limit, n ≈ 0.04 |
| particle 2: \|α\|² at antinode, Δ = Ω | 2.33×10⁵ | **inferred**: g = 0.2 minimum at k y_eq ≈ 0.2π |
| heterodyne efficiency η | 0.055 | **set** so the Δ = 0.8 MHz Stokes peak is 1.5 × shot noise |

The paper quotes n_fs^BA ≈ 0.07 for particle 1. With Γ_BA = 0.5 kHz and γ_opt from the n = 0.5
minimum, this model gives Γ_BA/γ_opt(antinode) = 0.024. The two particles may have different Γ_BA,
and the paper's estimate uses SI parameters, so this was not forced.

## Input–output relations

SLHQS gives, in the quadrature basis (states `cav_x, cav_p, lib_x, lib_p`; inputs
`cav_x, cav_p, pn_x, pn_p, fs_x, fs_p, gas_x, gas_p`):

    A = [ -κ/2    Δ     0      0
          -Δ    -κ/2   -2g     0
           0      0   -γg/2    Ω
          -2g     0    -Ω   -γg/2 ]

    B = [ -√κ   0    0   2√Sφ αi   0    0     0     0
           0   -√κ   0  -2√Sφ αr   0    0     0     0
           0    0    0     0       0    0   -√γg    0
           0    0    0     0       0  -√(2μ)  0   -√γg ]

    C = [ √κ        0         0      0          D = I₈
          0         √κ        0      0
          2√Sφ αr   2√Sφ αi   0      0
          0         0         0      0
          0         0       √(2μ)    0
          0         0         0      0
          0         0       √γg      0
          0         0         0     √γg ]

This is the printed SLHQS result. The two Hermitian ports (`pn`, `fs`) are visible in it: their
p-quadrature input drives the system (a force with no damping) and only their x-quadrature output
carries the signal.

The output relation used for detection is a_fs,out = a_fs,in + √(μ/2)(b + b†). The heterodyne
spectrum normalized to shot noise is S_het/S_sn = 1 + η S_N(δ) with the normally ordered output
spectrum

    S_N(δ) = Σ_j n_j |T_{fs_a, j_a}(−δ)|² + (n_j + 1) |T_{fs_a, j_adag}(−δ)|²

where T is the SLHQS `transfer_function` in the annihilation-creation basis (`model.jl:190`). The
argument is −δ because SLHQS evaluates at s = iω, the e^{+iωt} component, while an annihilation
operator's content at optical offset +δ oscillates as e^{−iδt}. Stokes light (n + 1) is at δ = −Ω and
anti-Stokes light (n) at δ = +Ω. The paper states only a_aS/a_S = n/(n + 1); the model reproduces
it (Verification c).

## Figures

Experimental points cannot be reproduced. Every curve is theory.

### Fig. 2: sideband thermometry and detuning scan (`figures/fig2_sideband_thermometry.png`): partly

- **2a**: heterodyne spectrum at Δ/2π = 0.8 MHz, k y_eq = 0.1π, with the cavity lineshape. Reproduced
  in form: Stokes peak at −1.08 MHz, weaker anti-Stokes peak at +1.08 MHz, and the cavity Lorentzian
  centred at +0.8 MHz. The cavity lineshape is drawn twice: from a Breadboard FP (peak at 0.8000 MHz,
  FWHM 329.7 kHz) and from the SLH κ; they overlap. The absolute height is set by η (assumed).
- **2b**: Stokes / anti-Stokes zooms for Δ/2π = 0.8, 0.9, 1.0, 1.1 MHz. Reproduced in trend: the
  peaks broaden and drop as Δ → Ω and the anti-Stokes/Stokes ratio falls (n = 1.34, 0.86, 0.58,
  0.50). The model's optical spring shifts are +0.36, +0.43, +0.33, −0.20 kHz; the zooms are centred
  on the shifted peaks, as the paper's are. Widths are γ_opt = 0.52–2.05 kHz; the paper's widths are
  not stated numerically.
- **2c**: n vs Δ at k y_eq = 0.1π, no noise eater. Minimum n = 0.501 at Δ/2π = 1.09 MHz; paper:
  0.5(3) at 1.13 MHz. The minimum value is matched by construction (it fixes particle 1's γ_opt);
  its position is a prediction and lies 40 kHz (0.12 κ) below the paper's. The band is Sφ × 0.7–1.3,
  not the paper's uncertainty budget, which is in the SI.

### Fig. 3: position and phase-noise dependence (`figures/fig3_position_phase_noise.png`): partly

- **3a**: n vs k y_eq at Δ = Ω. Particle 1 (g = 0): minimum 0.502 at 0.101π (paper 0.5 at ≈0.1π;
  both fixed by construction). Particle 2, g = 0.2: minimum 0.204 at 0.202π (paper 0.25 at ≈0.2π;
  position fixed by construction, value predicted, 0.82× the paper's). Particle 2, g = 1: monotonic,
  minimum 0.063 at the antinode (paper 0.04(1), so 1.6×). Back-action limit (Sφ = 0) at the antinode:
  0.042. The shapes match the paper's description: a minimum away from the node without the noise
  eater, moving towards the antinode as g increases, and monotonic at g = 1.
- **3b**: libration spectrum at the antinode for g = 0, 0.2, 1 (n = 2.6, 0.33, 0.063), in α_zpf²/Hz
  with α = α_zpf(b + b†), one-sided symmetrized, so ∫S df = 2n + 1. The area shrinks with g at fixed
  width, as in the paper. The paper's calibration convention and peak centre (its axis spans
  1.080–1.095 MHz) are not stated, so heights are not compared. The model peak is at 1.0795 MHz.
- **3c**: n vs g at the antinode, Δ = Ω: n(0) = 2.6 (paper: above 1), n(0.2) = 0.33, n(1) = 0.063,
  approaching the back-action limit 0.042. Band: Γ_BA = 0.4–0.6 kHz (the paper's 0.5(1)).
- **3d**: γ_opt from the slow eigenvalue of A, 15.8 kHz, independent of g (as the paper observes).
  Γ = n γ_opt falls from 41 kHz at g = 0 to 1.0 kHz at g = 1; Γ_BA = 0.5 kHz is the floor. The
  remaining 0.5 kHz at g = 1 is residual phase noise (0.31 kHz) and the cavity Stokes term
  (κ/4Ω)² γ_opt (0.09 kHz).

Purity at the lowest occupation (particle 2, g = 1): 0.888 from the mechanical covariance,
1/(2√det V_m), equal to 1/(2n + 1) = 0.888 (the state is thermal). Paper: 92 % at n = 0.04.

Not reproduced: Fig. 1 (schematic; the inset is data). The Breadboard diagram
`figures/diagram_cavity.png` shows only the two-mirror cavity; Breadboard has no component for the
particle or the tweezer.

## Verification

All numbers are printed by `model.jl`.

a. **Drift and diffusion.** A and B N Bᵀ from SLHQS against matrices written by hand from the
   Heisenberg–Langevin equations (`model.jl:221`): |ΔA|max = 0, relative |ΔD| = 1.3×10⁻¹⁷.
   Covariance from `LinearAlgebra.lyap` against a vectorized Kronecker solve: 1.2×10⁻¹³.
b. **Master equation.** QuantumOptics steady state of the same H and Lindblad operators (`model.jl:249`):
   particle 2, antinode, g = 1: n = 0.06318 vs Lyapunov 0.06317 (1.8×10⁻⁴, Fock cutoffs 3, 7);
   particle 1, 0.1π, g = 0: 0.50071 vs 0.50171 (2.0×10⁻³, cutoffs 7, 7; the residual falls with the
   cavity cutoff: 5.4×10⁻³ at 5, which shows the phase-noise-driven cavity state is non-thermal,
   V_xx = 0.78, V_pp = 0.83).
c. **Sideband thermometry.** The ratio of anti-Stokes and Stokes areas of the SLHQS heterodyne
   spectrum against n/(n + 1) from the Lyapunov solution: Δ = 0.8 MHz: 0.5729 vs 0.5729; Δ = 1.1 MHz:
   0.3333 vs 0.3339. The occupation inferred from the spectrum is within 0.2 % of the covariance value.
d. **Spectrum shape.** S_N against the hand Lorentzian (μ/2)[n L(δ − Ω') + (n + 1) L(δ + Ω')] with
   γ_eff, Ω' from the eigenvalues: maximum deviation 1.6×10⁻³ of the peak within ±50 kHz of the
   peaks (Δ = 0.9 MHz).
e. **Rate equation.** n = (γ_g n_th + Γ_BA + Γ_φ + A₊)/(γ_g + A₋ − A₊), with
   A_∓ = g²κ/(κ²/4 + (Δ ∓ Ω)²) and Γ_φ = g² Sφ |α χ_c(Ω) − (α χ_c(−Ω))*|²,
   χ_c(ω) = 1/(κ/2 + i(ω + Δ)). Against the Lyapunov solution: 3.5×10⁻³ over the Fig. 2c scan,
   3.8×10⁻³ and 9×10⁻³ for the Fig. 3a curves at g = 0 and 0.2, and 3.4×10⁻² for g = 1. The last
   is beyond weak coupling: g₀/κ = 0.11, and γ_opt from the eigenvalue is 15.8 kHz against 15.0 from
   the rate formula. The rate equation also fixes the inferred parameters, so the figures are
   consistent with it by construction at the calibration points.

The first version of this check disagreed by up to 20 % at Δ = 0.75 MHz, with the error depending
on the phase of α. The bug was in my hand formula for Γ_φ (a missing conjugate on χ_c(−Ω)), not in
SLHQS. A cavity-only response computed from the drift matrix found it.

## Package notes

### SLHQuantumSystems

1. **No input noise states, no steady-state covariance.** Thermal and classical-noise inputs, with an
   occupation per port, are the core of this paper. A `QuantumStateSpace` holds A, B, C, D and port
   names only (`abcd.jl:27-41`). Nothing in `src/` mentions covariance, spectra, `lyap` or thermal
   inputs (grep). I built the symmetrized input matrix by hand, `Nin` (`model.jl:151`), and called
   `LinearAlgebra.lyap(A, B*Nin*B')` (`model.jl:160`). Port order and the (x, p) interleaving have to
   match `input_names` by hand. Would help: an input-state spec per port (n_th, squeezing, classical
   PSD) carried by the state space, and `covariance(qss)` / `occupation(qss, mode)`.
2. **No output spectrum, and an undocumented sideband convention.** Sideband asymmetry needs the
   normally ordered spectrum of an output port at ±Ω. I wrote it from `transfer_function` in the
   annihilation-creation basis (`model.jl:190-199`, and again for the libration, `model.jl:201-213`).
   The sign is the trap: `transfer_function` evaluates at s = iω (`fresponse.jl:53`), so the
   annihilation operator's content at optical offset +δ is at ω = −δ. Stokes and anti-Stokes swap
   if this is missed, and nothing in the docs says which side is which. I found it by checking which
   ω gives the mechanical resonance in `T[:lib_a, ...]`. Would help: `spectrum(qss, "fs_out", δ;
   inputs = ...)` returning the normally ordered and symmetrized spectra, with the frequency sign
   documented.
3. **Coherent drives cannot be expressed, and there is no linearization.** The coherent-scattering
   drive is a linear term E(a + a†) in H. SLHQS rejects it: "Op[cav_a] term of the Hamiltonian is not
   quadratic" (`abcd.jl:472`; `abcd.jl:345` in the other basis). The equivalent constant in L is
   rejected too: "L[1] contains a constant term E (a coherent drive), which the linear ABCD model
   cannot represent" (`abcd.jl:490`). Both checked with a three-line script. So the elastic amplitude
   α, and the linearized frequency-noise coupling −φ̇(α* d + α d†), were derived by hand and passed
   in as numbers αr, αi (`model.jl:42, 97, 143-149`). Would help: `linearize(slh; drives)` that
   solves for the classical steady state and returns the displacement plus the linear SLH of the
   fluctuations, ideally from the nonlinear H = Δa†a − φ̇ a†a + E(a + a†) + g(a + a†)θ.
4. **Classical noise as a port: worked, with a caveat.** A Hermitian L with vacuum input gives a
   white classical force with no damping. SLHQS handled it without complaint, including complex
   coefficients (`model.jl:42`), and the master equation agrees (Verification b). It cannot express
   coloured noise (the noise-eater loop filter, the frequency dependence of Sφ) without adding filter
   modes by hand, so I assumed white noise and a closed-form gain law. Would help: a classical-noise
   input type with a PSD, or a documented filter-mode recipe.
5. **Picking the mechanical eigenmode.** γ_opt and the spring shift come from the eigenvalues of A.
   At Δ ≈ Ω the cavity eigenvalue also sits near ±iΩ, so selecting by frequency picked the cavity
   (γ = 314 kHz in my first Fig. 3d). Now selected as the slowest decaying (`model.jl:167`). My bug,
   but a `modes(qss)` helper that labels eigenvalues by participation would prevent it.
6. **PhaseSpace modes cannot use the annihilation-creation basis** (`abcd.jl:439-441`), which the
   spectrum construction needs. I used a `FockSpace` libration, which is natural here; for a free
   mass it would not be.
7. **Detection efficiency.** η is applied by scaling the spectrum. A beamsplitter SLH concatenated in
   front of the detector would be the in-package way; with no spectrum function it gains nothing.

Worked well: `SLH` construction and name checks; the drift matrix matched the hand derivation
exactly (`abcd.jl:459-523`); string/symbol indexing of `transfer_function` (`T["fs_a", "gas_adag"]`,
`T[:lib_a, ...]`); `substitute` cost after first use is 1.3 ms per parameter point (0.8 s first
call), so the roughly 1300 Lyapunov solves for the figures are not a bottleneck. `QuantumStateSpace`
build: 12.5 s quadrature (mostly compilation), 3.6 s annihilation-creation.

### Breadboard

1. **FP lineshape: worked.** `build_network(FP; overrides)` with mirror T and the static detuning θ
   gave the cavity transmission with FWHM 329.7 kHz for the target 330 kHz, peaked at the requested
   0.8000 MHz (`model.jl:318`). The sign convention for θ (θ = Δ L/c puts the resonance at +Δ) is not
   in the docstring of `linearspace` (`src/models/LinearSpace.jl`), which says θ = −ω₀L/c folds in a
   carrier; I confirmed the sign from the peak position.
2. **No route from Breadboard to SLHQS.** The cavity's κ had to be entered twice: as mirror T and
   an assumed length (10 mm; not in the main text) for Breadboard, and as κ for SLHQS. A
   single-mode reduction of a Breadboard cavity to an SLH (κ, Δ from the network) would remove that.
3. **No scatterer, no mechanics.** The essential element of this experiment, a point scatterer that
   couples the tweezer into the cavity mode with a motion-dependent amplitude, has no Breadboard
   component. `render(FP, ...)` drew the cavity (`figures/diagram_cavity.png`) but not the particle
   or the tweezer.

### Other

- QuantumOptics `steadystate.eigenvector` with sparse operators failed: "Arpack's eigs() algorithm
  failed; try using DenseOperators". Dense operators work but cost 91 s at Fock cutoffs (7, 7) with
  4 BLAS threads (`model.jl:262`).
