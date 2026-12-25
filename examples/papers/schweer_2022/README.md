# Schweer et al. 2022: cascaded all-optical coherent quantum-noise cancellation

J. Schweer, D. Steinmeyer, K. Hammerer, M. Heurs, "All-optical coherent quantum-noise cancellation
in cascaded optomechanical systems", Phys. Rev. A 106, 033520 (2022).

Run: `julia --project=examples/papers examples/papers/schweer_2022/model.jl` (about 3.5 min, including package loading). Files:
`components.jl` (SLH systems, cascades, parameter sets), `noise.jl` (force-noise spectral density,
closed forms, an independent implementation of the paper's Appendix B, the verification run),
`figures.jl`, `model.jl` (prints H, L, S, ABCD, runs the checks, writes `figures/`).

The model was built from the paper's text only. No page images were available, so curve shapes
could not be compared by eye with the published figures. Comparisons below are against the
paper's equations and the numbers quoted in its text.

## System

An optomechanical force sensor (OMS) and an all-optical effective negative-mass oscillator (NMO),
joined by one light field, in either order (NMO → OMS or OMS → NMO). Frequencies are in units of
ωm, so ωm = 1.

**OMS** (Eq. 1). Cavity mode `cav` and a mechanical mode `m` on a `PhaseSpace` (x, p in units of
the zero-point width, [x, p] = i):

    H_OMS = Δ c†c + ωm/2 (x² + p²) + g x (c + c†)/√2        (= g x_m x_om)
    L = [√κin c, √κloss c],  S = I₂,  ports in, loss

**NMO** (Eq. 3). Meter mode `c` and ancilla `a`:

    H_NMO = Δc c†c + Δa a†a + gBS (a c† + a† c) + gDC (a c + a† c†)
    L = [√κcin c, √κcloss c, √κa a],  S = I₃,  ports in, loss, abath

**Loss** (Eq. 37). A two-port element with no modes: S = [√η −√(1−η); √(1−η) √η], L = 0, H = 0.
One instance (`prop`) between the systems, one (`det`) before detection.

**Cascade.** `concatenate("cqnc", nmo, prop, oms, det)` and then `feedbackreduce` with
`nmo_out => prop_in, prop_out => oms_in, oms_out => det_in` (NMO → OMS) or
`oms_out => prop_in, prop_out => nmo_in, nmo_out => det_in` (OMS → NMO)
(`components.jl:62-73`). Both orders come from the same code; only the connection list differs.
The series product adds `(i/2)√(η κcin κin)(c_nmo† c_oms − c_nmo c_oms†)` to H, and the drift
matrix gets the one-way block −√(η κcin κin) I₂ from the first cavity to the second (printed in
section 2 of the output).

**Integrated setup** (Fig. 6 only, Wimmer et al. 2014). One SLH with `cav`, `m` and `a` in one
Hilbert space and both coupling Hamiltonians on the same cavity mode (`components.jl:49`).

**How the non-optical pieces are represented**

- Mechanical damping. The paper damps the momentum only (Eq. 2b: ṗ = −ωm x − γm p − g x_om + √γm F).
  No Lindblad operator does this, so the SLH has no mechanical port, and −γm is added to the
  (m_p, m_p) entry of A after substitution (`components.jl:89-95`). A variant with a Markov bath
  port, L = √(γm/2)(x + ip), damps x and p by γm/2 each (`components.jl:25`,
  `cascade(order; markov = true)`). The two agree to 4.3e-6 for Table I without thermal noise and to
  4.4e-3 for Table II at 4 K, where the port lets thermal noise into x as well as p.
- Force input F (signal plus thermal). A state input on m_p with weight √γm, read from the state
  columns of `transfer_function` (`T["det_out_p", :oms_m_p]`). No port is needed.
- Thermal noise. The paper's thermal force has ⟨F_th F_th⟩ = n_th δ and enters like the signal, so
  it adds n_th = k_B T/ħωm to S_F (n_th = 1.667e5 at 4 K and 500 kHz). In the Markov-port variant it
  is (n_th + ½) per quadrature on the port. Figs. 2–5 neglect thermal noise, as the paper does, and
  also the mechanical vacuum noise, which the paper's Eq. (13) does not contain.
- Optical losses. Intracavity loss: a second port per cavity, κin = η_esc κ, κloss = (1 − η_esc) κ
  (Eq. 40). Propagation and detection loss: the beam-splitter element above.
- Added force noise: S_F = S_pp,noise / |T_pF|² at `det_out_p`, with ½ per quadrature for every
  vacuum input (Eq. 12, Appendix B; `noise.jl:10`).

**Parameters.** Table I (Figs. 2–5): γm = 10⁻³, κom = 10; matched NMO unless stated: κa = γm,
Δa = −ωm, Δc = Δom = 0, κc = κom, gBS = gDC = g/2. Table II (Fig. 6): γm = 10⁻⁸, κc = 4, κom = 0.99 κc,
Δa = −0.99, κa = 0.4, g = 1, gBS = 1.01 g/2, gDC = 0.97 g/2, η_esc = 0.9 for both cavities,
η_prop = η_det = 0.97, T = 4 K. Choices not stated in the paper:

- Figs. 2, 3, 5 plot S_F at the optimal measurement strength at each frequency (minimum over g with
  the NMO couplings scaled with g). The text derives Eqs. (30), (35), (36) this way and the
  captions quote those results. The minimum is a grid search over 256 values of g in
  [10^−2.5, 10^6], refined by a parabola in log g (`noise.jl:35`).
- Fig. 2: κa = 0.1 ωm and κa = 10 ωm (the caption says only "κa < ωm" and "κa ≫ ωm").
- Fig. 6 integrated setup: one cavity with κ = κom, η_esc = 0.9, detection efficiency 0.97, and the
  Table II ancilla values.

## Input–output relations

SLHQS gives the ABCD matrices in the quadrature basis (x = (a+a†)/√2, p = i(a†−a)/√2, the
paper's convention). Its output convention is out = in + L; the paper's (Eqs. 5–6) is
out = L − in. That flips the sign of every output field and leaves every spectral density
unchanged.

- OMS drift matrix: equal to Eq. (B10a) to 1.1e-16 once −γm is added on m_p. NMO drift matrix:
  equal to Eq. (B11a) exactly. The B matrices are −Kin of Eqs. (B10b), (B11b) (sign from the output
  convention).
- The symbolic transfer function of the OMS, out_p ← in_x, is
  (−g² κin ωm + (s² + ωm²) Δ κin) / det(sI − A). At Δ = 0 and κloss = 0 its magnitude is
  |χm| g² κ |χom|², the back-action term of Eq. (7).
- Cascades: 8 states, inputs `nmo_in, nmo_loss, nmo_abath, prop_vac, oms_loss, det_vac` (NMO → OMS),
  and the force as a state input. The force-noise spectral density from these I/O relations equals
  the paper's Eq. (20) and Appendix B to rounding (next section).

## Figures

| Paper figure | File | Status |
|---|---|---|
| Fig. 2 | `figures/fig2_kappa_a_mismatch.png` | reproduced (κa values assumed) |
| Fig. 3 | `figures/fig3_measurement_strength_mismatch.png` | reproduced |
| Fig. 5 | `figures/fig5_gBS_gDC_mismatch.png` | reproduced as a formal spectrum; panel (b) needs an unstable NMO (see below) |
| Fig. 6 | `figures/fig6_table2_4K.png` | reproduced; one assumption for the integrated curve |
| Figs. 1, 4 | — | schematics, not drawn |

**Fig. 2** (κa ≠ γm). κa = 0.1: S_F/S_SQL = 0.053–0.061 for ω ≤ 0.1 ωm. Eq. (31) gives
κa/2ωm = 0.050. κa = 10: S_F/S_SQL = 1.15 at ω = 0.01 and 5.09 at ω = 100, so no gain at low
frequency and worse than the SQL at high frequency, as the caption says. The envelope equals Eq. (29)
minimised over G to 2.5e-5. That minimum is |χm + χa|/(γm|χm|²) + (ancilla term). The extracted
text of Eq. (30) shows |χm| in the denominator, not |χm|². This may be a text-extraction error; it
was not checked against a page image.

**Fig. 3** (Γa ≠ Γom). At ω = 0.01 and ω = 100, S_F/S_SQL against Eqs. (35)/(36):
Γa = Γom (δ = Δ = 0.9): 0.0005 (= S_CQNC/S_SQL; Eq. 35 gives perfect cancellation) and
0.1900 (Eq. 36: 0.19). δ = 0.9, κc = κom: 0.1005 and 0.1005 (0.10 and 0.10). g = ga, Δ = 0.9:
0.1117 and 0.1000 (0.111 and 0.10). For that last case S_F/S_CQNC = 1.0000 at ω* = 4.7434 ωm, which
is Eq. (33) with κom = 10.

**Fig. 5** (gr = ±0.2, both orders). gr = +0.2: S_F/S_SQL = 0.233 (NMO → OMS) and 0.176 (OMS → NMO)
at ω = 0.01, about 0.62 at ω = 10, and 1.000 at ω = 100. So OMS → NMO does better, and there is no
gain at high frequency, as the text says. gr = −0.2 gives the same low-frequency values (0.233,
0.176) if the formal frequency-domain expression is minimised over all g. But for gr < 0 the NMO is
dynamically unstable above g = 0.114 (eigenvalues of A; adiabatic elimination of the meter gives
√(κa κc/4|gr|) = 0.112). The optimal g lies above that threshold at 659 of 662 frequencies. If g is
restricted to stable values, S_F is about 107 S_SQL at low frequency (dotted curves in panel (b)),
because G ≤ 4·0.114²/10 leaves the shot noise near 100 S_SQL. So with Table I, no stable coupling
gives a sub-SQL S_F at low frequency when gr = −0.2, whatever g the paper used. Panel (b) is
therefore a formal (non-stationary) spectrum. The paper does not discuss stability. The small
wiggles near ω = 1 in panel (a) come from the g grid.

**Fig. 6** (Table II, 4 K). S_F/S_SQL at ω = 0.1 ωm: NMO → OMS 0.803 (the paper says "a reduction of
20% below the SQL"); integrated 0.760 ("almost comparable"); OMS → NMO 1.379 ("no sub-SQL
sensitivity"). OMS → NMO is above the SQL at every plotted frequency, so the y-axis runs to 1.5. The
paper's axis is described as 0.5–1, and the curve's position in the published figure could not be
checked.

## Verification

All checks are printed by `model.jl`, section 3.

| Check | Residual |
|---|---|
| OMS and NMO drift matrices vs Eqs. (B10a), (B11a) | 1.1e-16, 0 |
| OMS alone, S_F vs Eq. (13), ω ∈ [0.01, 100] | 3.1e-15 (relative) |
| Lossless cascade with κa ≠ γm, Δa ≠ −ωm, Ga ≠ Gom vs Eq. (20) | 1.5e-12 (NMO → OMS), 6.1e-15 (OMS → NMO) |
| Full model (losses, gBS ≠ gDC, thermal noise) vs an independent plain-matrix implementation of Appendix B (Eqs. B1–B12) | ≤ 2.7e-13 for both orders, Table II and a Table I/gr = −0.2 point; 1.4e-15 for the integrated setup |
| Optimal S_F/S_SQL at ω = 0.05, η_prop = 0.8 vs Eqs. (38)/(39) | 0.4476 vs 0.4472; 0.5596 vs 0.5590 |
| Same, η_c = 0.9, η_om = 0.8 vs Eqs. (41)/(42) | 0.6376 vs 0.6374; 0.9967 vs 0.9958 |
| Fig. 2 envelope vs Eq. (29) minimised over G | 2.2e-5, 2.5e-5 |

The loss-formula residuals (≈1e-3) are the CQNC floor and the ω/κ terms that the closed forms
drop. Eq. (42) was read as √(η_c + η_om − 2η_cη_om)/(η_om |1 − η_c κc χc|²); the numbers confirm
that |1 − η_c κc χc|² is in the denominator.

## Package notes

Ranked by how much each cost.

### SLHQuantumSystems

1. **The paper's mechanical damping cannot be written as an SLH.** Needed: ṗ = … − γm p with no
   damping of x (Eq. 2b), the standard viscous-damping model. A Lindblad port L = √γ b damps both
   quadratures by γ/2. Workaround: no mechanical port, and −γm added to A after `substitute` by
   rebuilding the `QuantumStateSpace` with its positional struct constructor
   (`components.jl:89-95`). That depends on the field order of an internal struct
   (`abcd.jl:27-41`), and the edit has to be repeated after every `substitute`. Here the Markov port
   is numerically equivalent (4.3e-6), but only because Qm ≥ 10³ and thermal noise is small. What
   would remove it: a supported way to add non-Lindblad linear terms (a damping matrix, or a
   "classical/viscous bath" element) to a state space, or a documented `QuantumStateSpace(sys; A = …)`
   copy-with-changes.
2. **No noise budget or spectral density.** Needed: S_pp at one output from a list of input
   noise levels (vacuum ½, thermal n + ½, zero for an ignored port), divided by a signal response.
   Workaround: a loop over `input_names` with hand-set weights (`noise.jl:10-26`). This is the core
   of every figure. What would remove it: `output_spectrum(T, out; input_noise = Dict(port => level))`
   and a signal-referred variant. The state-as-input columns of `transfer_function`
   (`fresponse.jl:70`) worked well for the force; no extra port was needed.
3. **`transfer_function` does not check stability.** For gr < 0 the NMO is unstable for
   g > 0.114, and `transfer_function` returns finite numbers, the formal (iω − A)⁻¹, with no warning
   (`fresponse.jl:67-77`). This is how the paper's Fig. 5(b) can be computed from an unstable model.
   Workaround: `isstable` from the eigenvalues of A (`noise.jl:28`). What would remove it: a
   warning or a flag when A has eigenvalues with Re ≥ 0.
4. **Parameters by name.** `substitute` needs the `Num` objects. After `concatenate` they have
   promoted names (`oms_g`, `nmo_gBS`) that are not bound to any Julia variable, and a physical
   parameter shared between subsystems (ωm, γm) becomes several unrelated symbols. Workaround: look
   them up by string in `parameters(Q)`, and check for missing values (`components.jl:78-88`).
   Listing the variables that actually occur in A, B, C, D needed the internal
   `SLHQuantumSystems.flattencomplex` (`components.jl:85`), as the package does itself before
   `get_variables` (`abcd.jl:122`, comment at `abcd.jl:606-608`). Whether it is needed for these
   entries was not tested.
   `parameters(Q)` also lists subspace parameters (`nmo_a_L`, `oms_m_m`) that appear nowhere in the
   matrices (`abcd.jl:120`). What would remove it: `substitute(Q, "oms_g" => 1.0, …)` with string
   keys, an error for unknown or missing names, and a way to tie parameters across subsystems.
5. **Parameter sweeps re-substitute symbolically.** The optimal-G envelopes need 256 values of g ×
   4–8 curves. Each `numeric` call is about 12 ms (substitute) plus about 3 ms for
   `transfer_function` at 660 frequencies, so Fig. 5 took 58 s with stability checks. Acceptable
   here, but a compiled numeric builder (`build_function` of A, B, C, D in the free parameters)
   would make sweeps and optimisation cheap.
6. **No loss or beam-splitter component; components do not share a Hilbert space.**
   `componentlibrary.jl` has `cavity` and `squeezing_cavity` only. `cavity` has one port, so it
   cannot carry intracavity loss, and there is no way to add an interaction Hamiltonian between the
   modes of two already-built components. Workarounds: `loss_slh` (`components.jl:42`), and the OMS,
   NMO and integrated setup written as monolithic SLHs. The integrated setup repeats both
   Hamiltonians (`components.jl:49-58`). What would remove it: `beamsplitter(name)` and
   `loss(name)` components, a cavity with N ports, and an `add_hamiltonian(sys, Hint)` (or
   `couple`) that adds terms to a concatenated system.
7. **Every port needs an output name**, even for loss and bath ports whose outputs are never used
   (`lossout`, `abathout`, `dump`). Minor boilerplate.
8. **Float √2 versus symbolic √2.** Writing the coupling as `g/sqrt(2) * x * (c + c')` puts a
   Float64 1/√2 into H. The quadrature builder multiplies by `1/sqrt(Num(2))` (`abcd.jl:529`), so A
   shows `(-1.41421g)/sqrt(2)` and the symbolic transfer function shows `-0.9999999999999998 g²`
   instead of −g². Cosmetic; numerics are unaffected. `sqrt(Num(2))` in user code avoids it, but
   that is not documented.
9. **Unsimplified entries.** After `feedbackreduce`, the cascade's A[1,1] reads
   `-(1//2)nmo_κcloss - (1//2)nmo_κcin*prop_η - (1//2)nmo_κcin*(1 - prop_η)`, which does not
   collapse to −κc/2 (`expandsimplify`, `abcd.jl:612`). Cosmetic.

What worked well: `concatenate` + `feedbackreduce` built both cascade orders from one function,
changing only the connection pairs. Building the SLH cascades and their state spaces took 9.2 s
for both, including first-call compilation. PhaseSpace operators mixed with ladder operators in one
H and L worked without trouble in the quadrature basis. The symbolic transfer function of the
4-state OMS was quick and readable. Name-based indexing (`T["det_out_p", :oms_m_p]`) made the
noise code short. All results agreed with an independent implementation to ≤ 3e-13.

### Breadboard

Not used. The paper has no propagation delays or interferometer topology. Its dynamics (cavity
modes with a mechanical oscillator, and a two-mode down-conversion coupling between a and c) cannot
be expressed in Breadboard. Component scattering matrices are frequency-independent constants
(`scatter(c, p)`, `src/declare.jl:194`, `src/fields.jl:260`), so dynamics come only from delays.
There is no mechanical element, no parametric (a, a†) coupling, and no way to insert an SLH
system as a component (the source never references SLHQuantumSystems). A Breadboard component that
wraps a `QuantumStateSpace` would have allowed the passive parts (the loss elements and the link
between the subsystems) to be drawn and composed in Breadboard.
