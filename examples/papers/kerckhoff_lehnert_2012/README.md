# Kerckhoff & Lehnert 2012: superconducting microwave multivibrator

J. Kerckhoff and K. W. Lehnert, "Superconducting Microwave Multivibrator Produced by Coherent
Feedback", PRL 109, 153602 (2012), with its supplement (arXiv version, pp. 12-24).

Two tunable Kerr cavities (TKCs) and a quadrature hybrid form a coherent-feedback network that is
bistable (a set-reset latch) for balanced drives and astable (an oscillator) for one drive. The
paper built the network as an SLH model with QHDL/QNET and integrated its mean-field equations.
Here the same network is built with SLHQuantumSystems (SLHQS), its mean-field equations are derived
from the network SLH, and the linear regime is also built in Breadboard with real cable delays.

Run: `julia --project=examples/papers examples/papers/kerckhoff_lehnert_2012/model.jl` (about 4 min; output in `model_output.txt`).

| file | contents |
|---|---|
| `network.jl` | SLH components (TKC, linearised TKC, beamsplitter, loss, phase, coherent drive) and the network |
| `meanfield.jl` | mean-field equations from any SLH (SecondQuantizedAlgebra commutators), compiled to a Julia function |
| `sim.jl` | normalised units, ODE integration (OrdinaryDiffEqTsit5) |
| `delay.jl` | the nonlinear network with propagation delays, hand-written (not representable in either package) |
| `breadboard_linear.jl` | the linear network in Breadboard (cavities from mirrors, delay lines) |
| `model.jl` | prints S, L, H, the mean-field equations, the comparisons below, and makes the figures |
| `eq14_comparison.csv` | mean-field coefficients vs supplement Eq. (14) |

## System

Components (supplement Eqs. 6-9):

- TKC: `S = -1`, `L = -i√(2κ) a`, `H = Δ a†a + (χ/2) a†²a²`. κ is the paper's field decay rate, so
  SLHQS's energy rate is 2κ. Δ = ω0 - ωp, χ < 0.
- Hybrid: two beamsplitters `S = [μ -ν*; ν μ]`, μ = 1/√2, ν = i/√2. Beamsplitter BA takes (In1,
  return from TKC0) to (TKC1, Out1); BB takes (In0, return from TKC1) to (TKC0, Out0).
- Each interconnection: TKC → phase `e^{iφ}` → loss (beamsplitter with power transmission η and a
  vacuum port) → hybrid. One lumped round-trip phase and loss per cable, as in supplement Fig. 7.
- Coherent drives W0, W1: `S = 1`, `L = α` (α = αr + iαi with real symbols), fed into In0, In1 by
  `concatenate` + `feedbackreduce` (the series product of supplement Eq. 11).

The network is one `concatenate` of 10 components and 10 `feedbackreduce` connections
(`network.jl:73`). Ports of the result: inputs `W0_in`, `W1_in` (vacuum inputs of the drives),
`L0_in2`, `L1_in2` (loss vacua); outputs `BB_out2` = Out0, `BA_out2` = Out1, `L0_out2`, `L1_out2`.

For the lossless network with π phases (supplement Eqs. 10-12) SLHQS gives

    S = [1/3  2√2i/3; 2√2i/3  1/3]   (rows Out1, Out0; columns In0, In1)
    L_Out0 = 2√2i/3 α0 + 1/3 α1 - √(2κ)/3 a0 + 2i√κ/3 a1
    H = Δ0 a0†a0 + Δ1 a1†a1 + (χ/2)(a0†²a0² + a1†²a1²) + (2√2κ/3)(a0†a1 + a1†a0) + drive terms

which is the paper's S_N and L_N except for the sign of the α1 term (below). The full printed S, L
and H, for the lossless and the lossy network, are in `model_output.txt`.

Parameters (supplement p. 19, normalised so that Δ_c = √3κ = 1 and |α|² is the drive power in
units of the critical power Pc): κ = 1/√3, Δ = 0.69, χ = -4κ²/(3√3), φ = 2.65 rad, 0.4 dB loss per
TKC pass (η = 10^-0.04). Physical scale: κ/2π = 15 MHz (main text p. 1), so one normalised time
unit is 6.13 ns and Δ = 0.69 is 17.9 MHz (the paper's 6.408 - 6.39 GHz). For Fig. 2: TKCs at
6.408 GHz, cable round-trip delay τ = 1/(385 MHz) = 2.60 ns (the "385 MHz period", p. 2).

The placement of the loss (after the TKC, not before) and its value were fixed by Eq. (14): with
the loss before the TKC, the drive coefficient of dz0/dt is off by 0.028; after it, by 0.002.

## Input-output relations

- Nonlinear network: mean-field equations `dz/dt = f(z, α)` and output amplitudes ⟨A_out⟩ = L(z, α),
  derived from the network S, L, H (`meanfield.jl`). For the lossless π network:

      dz0/dt = -(iΔ0 + κ/3) z0 - iχ0 |z0|² z0 - 2i(√2κ/3) z1 + (√(2κ)/3)(√2 i α0 - α1)

  The paper's Eq. (13) has `+α1`. Its own S_N has S[Out0, In1] = +1/3, and the series product
  fixes the α1 coefficient of L to that entry, so Eqs. (12)-(13) disagree with S_N on this sign.
  The paper's In1 is the negative of In1 here.
- With loss and φ = 2.65 (supplement Eq. 14), the 17 coefficients (`eq14_comparison.csv`):
  the 10 that do not involve α1, and with α1 → -α1 also dz0:α1, dz1:α1 and Out0:α1, agree with the
  paper to |diff| ≤ 0.0032 (≤ 0.8 % of each coefficient's magnitude). The other three (dz1:α0, Out1:α0, Out1:α1) agree in
  magnitude and imaginary part and differ in the sign of the real part. The model is symmetric
  under exchange of the TKCs (dz1:α0 = dz0:α1 here); the paper's Eq. (14) has dz1:α0 = conj(dz0:α1),
  which no exchange-symmetric linear network gives, so these three look like a printing or
  convention slip. The residual ≤ 0.003 was not traced (rounding of the paper's loss or κ
  would be enough; not tested).
- Linear regime (p ≪ 1): `QuantumStateSpace` of the network without Kerr terms and without drives
  (4 states TKC0_x, TKC0_p, TKC1_x, TKC1_p; 8 inputs and 8 outputs in the quadrature basis). The
  In1 → Out0/Out1 complex gains are read from the quadrature blocks,
  `T = G[out_x, in_x] + i G[out_p, in_x]` (`model.jl:151`).
- Linearisation about a fixed point ā: each TKC becomes `H = (Δ + 2χ|ā|²) a†a + (χ/2)(ā² a†² + h.c.)`
  (`network.jl:20`), a bilinear SLH, so the linearised network is an SLHQS `QuantumStateSpace`.

## Figures

All curves are theory; experimental data are not reproduced.

- **Fig. 2c-d, linear response** (`figures/fig2_linear_response.png`): reproduced. With TKCs far
  detuned, Out0 has its minimum near 6.42 GHz (-9.6 dB) and Out1 a dip at 6.322 GHz; the paper's
  Out1 dips are at about 6.31 and 6.50 GHz, i.e. the interferometer fringes here are shifted by
  ≈ +0.012 GHz (equivalent to ≈ 0.2 rad of cable phase). With co-resonant TKCs, Out0 shows the two
  peaks at 6.397 and 6.422 GHz and Out1 the three dips at 6.307, 6.398, 6.422 GHz, as in the paper.
  Phases differ from the paper's by constant offsets (port-phase conventions of the hybrid). The
  zero-delay SLH holds only static phases, so each frequency uses its own frame: Δ = 2π(f0 - f),
  φ(f) = 2.65 + 2π(f - 6.39 GHz)τ, 201 network builds (exact for a CW probe). The Breadboard
  network (dots), which has the cable delays, agrees (see Verification).
- **Fig. 3a, 3b, 3d, bistability** (`figures/fig3_bistability.png`): reproduced. Drives
  α0 = √p0, α1 = -√p1 here (in phase in the paper's sign of In1; "out of phase" in this model's). The
  other relative phases (0, ±π/2) are not bistable at the hold point. Up and down sweeps of one
  input over 12000 time units (74 μs), output averaged over 100 units (≈ 10 oscillation periods).
  The heatmaps show Out0 along the In0 sweeps. The bistable region (white contour) comes from a
  set/reset test at each point of a 0.1 Pc grid (start from the state after In0 → 2p0 + 0.5, or after
  In1 → 2p1 + 0.5, return, compare mean Out0), because a sweep only shows hysteresis where both
  edges of the region lie inside the sweep range. The region is a wedge with its apex near
  (0.5, 0.5) Pc, widening along the diagonal, with edges toward ≈ (3.1, 1.6) and ≈ (1.7, 3.3); at
  In1 = 1.6 it spans In0 = 1.0-2.8 and contains the hold point. The paper's simulated wedge (Fig. 3d,
  white lines) runs from ≈ (0.8, 0.8) to ≈ (3.1, 1.6) and ≈ (2.0, 3.1). The contour is ragged
  (isolated grid points where the set/reset step did not switch the state, near the astable region).
  The black dashed contour marks where the output oscillates (peak-to-peak > 0.1 Pc), which the
  paper's Fig. 3 does not show: with In0 ≫ In1 or both large the zero-delay model is astable.
- **Fig. 4b, latch** (`figures/fig4_latch.png`): reproduced. Hold (1.6, 1.6) after set gives
  (Out0, Out1) = (0.46, 2.57) Pc, after reset (2.55-2.57, 0.46-0.47); set (3.2, 1.6) gives
  mean (1.31, 3.27), reset (3.27-3.30, 1.30). Every set-hold leaves Out1 high and every reset-hold
  Out0 high, as in the paper. The set and reset states oscillate in this model (Out1 peak-to-peak
  2.3 Pc during set); the paper's 2 MHz detection bandwidth and its plotted mean would hide that.
  The ms time axis is only the schedule of Fig. 4b; the network settles in < 0.1 μs.
- **Fig. 5c, astable spectrum** (`figures/fig5c_spectrum.png`, left): reproduced. In0 alone,
  -2 to 5 dB: oscillation starts at 1.1 dB (0.1 dB grid; paper 1.2 dB) at 16.5 MHz (paper 17 MHz),
  rising to 19.0 MHz at 5 dB, with a second harmonic near 34-38 MHz.
- **Supplement Fig. 8c, astable traces at 2.58 dB** (`figures/figS8c_astable_traces.png`):
  reproduced. Period ≈ 0.058 μs (17 MHz); TKC0-incident power 0.26-1.97 Pc, Out0 0.36-2.09 Pc,
  TKC1-incident ≤ 1.0 Pc, TKC1 emission 0.3-0.6 Pc, as in the paper's panel.
- **Supplement Fig. 10, poles of the linearised network** (`figures/figS10_poles.png`):
  reproduced. Without delay a pole pair crosses the imaginary axis at 1.19 dB, ±16.7 MHz (paper 1.2
  dB, ±17 MHz). With the paper's delay approximation (e^{-sτ} on the blocks coupling TKC0 and TKC1,
  supplement Fig. 9), τ = 2.60 ns, the crossing moves to -1.85 dB, ±10.4 MHz (paper, with 2.5 ns:
  -1.6 dB, ±11 MHz). The poles are tracked from τ = 0 by Newton iteration on the exact
  characteristic function, not a 5th-order Padé approximant.
- **Not in the paper: nonlinear network with delay** (`figures/fig5c_spectrum.png`, right;
  `delay.jl`). With the full delay τ on both TKC-to-TKC paths, the oscillation starts at 0.4 dB
  at 13.2 MHz (14.0 MHz at 2.58 dB). This supports the paper's hypothesis in direction (delay lowers
  the onset and the frequency) but the delayed nonlinear model stays stable down to 0.4 dB, not
  -1.6 dB as the linearised approximation says, and not the ≈ -1 dB, 10 MHz of the data (Fig. 5a).
- Figs. 1a, 2a-b, 3c, 4a, 5a-b, 5d are data or schematics. `figures/breadboard_diagram.png` is
  Breadboard's rendering of its model.

## Verification

1. Network mean field vs supplement Eq. (14): 13 of 17 coefficients within 0.0032 (above).
2. SLH mean field vs hand-written network equations (`delay.jl` with τ = 0, the algebraic loop of
   the hybrid solved directly): output powers at 2.58 dB over 400 time units (an oscillating
   state) differ by ≤ 4.7e-8 Pc. With τ = 0.05 the 0 dB steady state agrees to 6 digits.
3. SLHQS linear state space vs Breadboard (independent: mirrors, delay lines, its own sign
   conventions): max | |T_SLHQS| - |T_BB| | over 6.3-6.5 GHz is 4.3e-5 (Out0) and 1.3e-4 (Out1)
   with physical 12.8 GHz-FSR cavities, 1.8e-9 and 5.4e-9 with 2 THz-FSR cavities (the single-mode
   limit); the phases agree to 8.7e-9 rad after conjugation and one constant. The conjugation and
   the cable-phase map ψ = π/2 - φ follow from the two packages' conventions: Breadboard's loop gain
   (1/2)η e^{2iψ} must equal the conjugate of SLHQS's -(1/2)η e^{2iφ}.
4. SLHQS state space of the linearised SLH vs finite-difference Jacobian of the mean-field
   equations: eigenvalues agree to 7.7e-8 over 29 drive powers.
5. Delay integrator step: at 2.58 dB the fundamental is 14.00 MHz with both h = τ/40 and τ/80
   (0.25 MHz frequency grid).

## Package notes

### SLHQuantumSystems

Worked well:

- `concatenate` + `feedbackreduce` on a nonlinear network (quartic H, c-number L entries for the
  drives) gives the right S, L, H: checks 1 and 2 above. Constant L entries are accepted by `SLH`
  (`slh.jl:41`, `qops(q) = []`), so a coherent drive is a one-line component and the series product
  needs no special support.
- The linearised network is an ordinary bilinear SLH, and `QuantumStateSpace` of it is correct
  (check 4), 0.6 s.
- `feedbackreduce` of 10 connections with numeric phases and symbolic κ, Δ, χ, α: < 0.5 s after
  compilation; 201 rebuilds + `QuantumStateSpace` took 9 s.

Missing or awkward, by cost:

1. **No dynamics for a nonlinear SLH.** Needed: mean-field (and ideally quantum) equations of
   motion from S, L, H. Wrote `meanfield.jl` (80 lines): Heisenberg drift
   `-i[X,H] + ½Σ(L†[X,L] + [L†,X]L)` with SecondQuantizedAlgebra's `commutator` and `normal_order`,
   replacing ladder operators by c-numbers, then `Symbolics.build_function`. This is what QHDL/QNET
   gave the paper directly. A `meanfield(slh)` / `heisenberg(slh, op)` export, returning a function
   or an ODEProblem, would remove it.
2. **Symbolic phases stall `feedbackreduce`.** With φ symbolic (S = cos φ + i sin φ), the
   loop-closing connection `"P1_out" => "BB_in2"` of the lossless network did not finish in 4 min
   (earlier steps 0.01-1.1 s); the lossy one ran > 10 min before being killed. Probably the
   `simplify(A.H + Hprime)` at `slh.jl:225` on trigonometric coefficients (not profiled). Workaround:
   numeric phases, and one network build per frequency for Fig. 2 (`model.jl:140`). A phase given
   as an opaque unit-modulus symbol, or no `simplify` in `feedbackreduce`, would help.
3. **Coherent drives block the state space.** `QuantumStateSpace` errors on a constant in L
   (`abcd.jl:383, 388, 485, 490`), and on the quartic Kerr term even with χ = 0 (`abcd.jl:345,
   472`). So the linear network is a second build with `kerr = false, drives = false`
   (`network.jl:8`), and the linearisation is a hand-written component (`network.jl:20`) plus
   Newton fixed points (`model.jl:499`). Needed: `linearize(slh, fixed_point)` that splits each mode
   into mean + fluctuation, drops c-number drives into the mean-field problem, and returns the
   fluctuation `QuantumStateSpace`.
4. **No delays.** The paper's main discrepancy (Fig. 5a vs 5c) is the zero-delay assumption, and
   SLHQS has the same one. Wrote `delay.jl` (70 lines, fixed-step RK4 with a history buffer) and a
   Newton tracker for the delayed characteristic function (`model.jl:517`). For the linear regime
   Breadboard has delays but no internal modes or nonlinearity, so the two packages cannot be
   combined on this network. Needed: SLH components joined by delay edges, exported as a delay
   differential equation (nonlinear) or a transcendental transfer function (linear).
5. **Component library is two cavities.** `componentlibrary.jl` has `cavity` and
   `squeezing_cavity`; beamsplitter, phase shifter, loss, coherent drive, Kerr cavity, and
   permutation are written here (`network.jl:8-58`). QNET had all of these as primitives.
6. **Sideband sign.** `transfer_function(sys, ω)` evaluates s = iω (`fresponse.jl:53`); for
   H = Δa†a the a → a response peaks at ω = -Δ (printed in `model_output.txt`). For a mode with
   a ∝ e^{-iωt}, a physical upper sideband is at negative ω. Not documented; it decides which side
   of a resonance a curve is on.
7. Smaller: complex amplitudes have to be assembled from the quadrature blocks or read in the
   annihilation-creation basis; every `OpticalMode` carries an unused length parameter `L`
   (`subspace.jl:67`), which shows up in `parameters(net)`; parameters are found by string name
   (`param` helper, `network.jl:103`); network ports keep component names (`BB_out2`), with no way
   to name them Out0/Out1; complex drive amplitudes were written as two real symbols to keep `conj`
   explicit (the earlier issue with promoting complex parameters was not re-tested).

### Breadboard

Worked well: `@model` with a nested cavity model, delay lines with static phase θ, `freqresp`
over 201 frequencies in < 4 s, agreement with SLHQS to 1e-9 in the single-mode limit (check 3);
`render` drew the network with no layout hints.

Missing or buggy:

1. **Bug: unwired port of a nested model.** A sub-model that exposes a port (`@port END = SHORT.b`)
   left unwired in the parent fails in `build_network` with `KeyError: key :env not found` at
   `network.jl:78` (`resolve_ext` looks up `:env` in `port_routes`). Reproducer: in
   `breadboard_linear.jl`, add `@port END = SHORT.b` to `TKCcav`. Workaround: do not expose the port.
2. No attenuator or one-port cavity component. Loss is a `mirror` with `r = 0` overridden, which
   warns on every build (`declare.jl:350`; silenced at `model.jl:191`). A TKC is two mirrors and a
   space; the cavity's other modes change |T| by up to 1e-3 at the physical 12.8 GHz FSR.
3. No internal-mode, nonlinear or phase-sensitive elements, so neither the Kerr network nor its
   linearisation (a squeezing-type element) fits; Breadboard covers only Fig. 2 here.
4. Conventions differ from SLHQS: Breadboard responses are the complex conjugates of SLHQS's
   for the same physical network, and its beamsplitter is real (r, t with signs), so the hybrid's
   port phases differ. Mapping the paper's 2.65 rad needed ψ = π/2 - φ (derived in Verification).
5. The diagram has no labels, and the attenuator is drawn as a curved mirror on top of the cavity's
   coupling mirror.

### What QHDL/QNET had that SLHQS lacks (as used in the paper)

A schematic-to-SLH front end, a primitive library (beamsplitter, phase, displacement, permutation,
identity), and output of the symbolic and numeric Heisenberg/mean-field equations of a network. The
paper's authors also lacked delays and wrote the linearised delay model by hand (supplement
Figs. 9-10); the same is true here.
