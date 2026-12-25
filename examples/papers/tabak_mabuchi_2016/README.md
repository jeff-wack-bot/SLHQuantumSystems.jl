# Tabak & Mabuchi 2016: trapped modes in passive linear delay networks

G. Tabak and H. Mabuchi, "Trapped modes in linear quantum stochastic networks with delays",
EPJ Quantum Technology 3, 3 (2016); arXiv:1510.08942.

Run: `julia --project=examples/papers examples/papers/tabak_mabuchi_2016/model.jl` (about 4 min, mostly compilation and figure output).

Files:
- `potapov.jl`: pole finding, Potapov factors, a plain ABCD cascade. Plain Julia, no package code.
- `bridge.jl`: Breadboard `ScatteringSystem` → Potapov factors → SLHQuantumSystems `SLH`
  (`delay_to_slh`), built two ways: the series product written out, and SLHQS
  `concatenate` + `feedbackreduce`.
- `model.jl`: the examples, checks and figures.

## System

A passive network of beamsplitters and delays (paper Eq. 8):

    x = M1 E(z) x + M2 x_in,   x_out = M3 E(z) x + M4 x_in,   E(z) = diag(e^{-z τ_k})
    T(z) = M3 (E(-z) - M1)^-1 M2 + M4                                   (Eq. 10)

Breadboard holds the networks and evaluates T(z) exactly (`sys(z)`, `freqresp`).

- Example 1 (§7.1, Fig. 7): `tabak_example_1()` from Breadboard. Three mirrors, r = 0.9, 0.4, 0.8;
  τ = 0.1, 0.23, 0.1, 0.17 (Eqs. 26–28). M1 has full rank.
- Example 2 (§7.2, Fig. 9): built as a raw `ScatteringSystem` from Eqs. 29–31, r = 0.9;
  τ = 0.1, 0.039, 0.11, 0.08. M1 has rank 3. [M1 M2; M3 M4] is unitary to 1.5e-17.
- Section 4 cavity (Fig. 3): one beamsplitter and one delay, r = 0.8, τ = 1 (Eq. 12), and the same
  followed by a delay τ = 1.
- Fabry–Pérot (Fig. 12): Breadboard `FP` model, `c = 1`, both mirrors r = 0.9, L = 1 (one-way delay 1).

The finite model. The poles p_k of T are the zeros of det(E(-z) - M1). Each simple pole gives one
Potapov factor (Eqs. 22, 40), which is one cavity mode:

    B_k(z) = I + 2Re(p_k) v_k v_k† / (z - p_k)
    SLH of B_k:  S = I,  L = √κ_k v_k a_k,  H = Δ_k a_k† a_k,  κ_k = -2 Re p_k,  Δ_k = -Im p_k

The factors are peeled off one at a time and multiplied with a constant unitary U fixed by
T(0) (§6.2):

    T(z) ≈ U B_M(z) ⋯ B_1(z)          (input side, the paper's Eq. 22; default)
    T(z) ≈ B_1(z) ⋯ B_M(z) U          (output side; used for Example 2, see below)

The SLH of the whole model is the series product of the stages (Gough–James):

    S = U,  L = U Σ_k √κ_k v_k a_k  (with the cascade order),
    H = Σ_k Δ_k a_k† a_k + Σ_{j after k} √(κ_j κ_k) (v_j† v_k a_j† a_k − h.c.)/2i

It has 2 ports and M Fock modes `m1 … mM`. The order-9 model of Example 1, as printed by
`model.jl`: S = [1 −0.008; 0.008 1]; modes (κ, Δ) = (0.902, 0), (1.295, ±10.903), (0.931, ±20.177),
(1.217, ±32.545), (1.021, ±40.602). Port names are the Breadboard ones (`in1`, `in2` → `out1`, `out2`;
`IN`, `OUT` for the FP).

Pole finding. For commensurate delays τ_k = n_k T0, det(I − M1 E(z)) is a polynomial of degree
Σ n_k in w = e^{−zT0} (§3.2). Its coefficients come from samples on the unit circle, its roots from a
companion matrix, and each root is polished by Newton on det(E(−z) − M1). The count is checked by the
argument principle on a rectangle (`winding_count`):

| network | T0 | degree | poles found | argument-principle count |
|---|---|---|---|---|
| Example 1 | 0.01 | 60 | 77 with \|Im p\| ≤ 400 | 77 in [−10,0]×[−400.5,400.5] |
| Example 2 | 0.001 | 329 | 18 with \|Im p\| ≤ 200.5 | 16 in Re ≥ −3, 18 in Re ≥ −40 |

The section 4 cavity reproduces Eq. 13, p_n = (ln r + 2πin)/τ, to 6e-17. The FP poles are
(ln r² + 2πin)/2, as expected.

## Input–output relations

SLHQS `QuantumStateSpace(slh, AnnihilationCreationBasis())` gives the ABCD model of the SLH
(A = −iΩ − C†C/2, B = −C†S, C = √κ v, D = S, paper Eqs. 41–43). For the order-9 model the
eigenvalues of A on the a-states equal the 9 poles to 6.4e-14, and D = U. In the quadrature basis
(SLHQS default) x and p decouple, because M1…M4 are real: T[out1_x, in1_x] = T11 to 9e-15 and
T[out1_p, in1_x] = 3e-15.

The transfer matrix T_M(iω) of the SLHQS model is compared with the exact Breadboard T(iω), on
801 points in ω ∈ [0, 100]:

Example 1, max_ω ‖T(iω) − T_M(iω)‖ (2-norm):

| M (poles \|Im p\| ≤) | ω ≤ 10 | ω ≤ 25 | ω ≤ 50 | ‖T_M†T_M − I‖ |
|---|---|---|---|---|
| 3 (12) | 0.099 | 1.99 | 2.00 | 2.8e-15 |
| 5 (25) | 0.059 | 0.230 | 2.00 | 7.4e-15 |
| 11 (55) | 0.025 | 0.067 | 0.200 | 1.6e-14 |
| 19 (100) | 0.015 | 0.037 | 0.081 | 2.3e-14 |
| 39 (200) | 0.0069 | 0.017 | 0.035 | 3.1e-14 |
| 77 (400) | 0.0035 | 0.0089 | 0.018 | 4.1e-15 |

M ≤ 39 are SLHQS transfer functions; M = 77 is the plain product (same function). Inside the band
the error falls as 1/M (`figures/fig8_convergence_vs_modes.png`): it grows linearly in ω, about
0.14 ω/ω_max, the signature of a small residual delay from the poles left out. The model is
unitary on the imaginary axis to machine precision at every M, as the construction guarantees.

Example 2 (singular M1): T itself is not approached, as the paper says. The singular term is the
feedforward delay τ2 on input In1 (§8.3, Fig. 11): T(z) = T_rest(z) F(z), F = diag(1, e^{−zτ2}).
‖T(z)‖ grows as Re z → −∞ (2.0, 13.8, 103 at Re z = −10, −40, −80) and ‖T F⁻¹‖ grows much more
slowly (1.4, 2.9, 4.5). With all 184 poles |Im p| ≤ 2000:

| extraction side | max_{ω≤100} ‖T F⁻¹ − T_M‖ | ‖F⁻¹ T − T_M‖ | ‖T − T_M‖ |
|---|---|---|---|
| output (T ≈ B⋯B U) | 0.053 | 1.59 | 2.00 |
| input (T ≈ U B⋯B, paper Eq. 22) | 1.59 | 0.053 | 2.00 |

So the product converges to T with the singular factor removed from the side opposite the
extraction. Peeling factors off the input side, as Eq. 22 does, puts the input feedforward delay on
the output side of the limit. The output-side extraction reproduces the paper's "T with feedforward
removed" (Fig. 10, black), and is used for Fig. 10.

Example 2 also has a family of poles at Re p = −35.371 = ln(0.2345)/(τ4 − τ2), spaced 2π/(τ4 − τ2)
= 153.25 apart (residue norm 509 at −35.37 ± 76.62i). Fig. 6 of the paper (Re s ∈ [−4, 4]) does not
show them. Counted by |Im p|, the pair at ±76.6i is the 7th and 8th pole, so the paper's orders
4, 6, 8, 10 correspond to |Im p| ≤ 40, 70, 80, 100 with this pair included. Without the family the
product does not converge to T F⁻¹ (error 1.5 at ω = 100 with 476 near-axis poles; scratch test).

## Figures

All transfer-function figures plot the SLHQS transfer function of the SLH built by `delay_to_slh`,
against Breadboard's exact T.

- **Fig. 3** (`fig3_complex_plane.png`): reproduced. T(z) of the section 4 cavity and of the cavity
  plus delay, coloured as mpmath `cplot` (hue = phase, lightness = 1 − 1/(1+|T|^0.3)), which matches
  the paper's colours (uniform cyan for T ≈ −r at large Re z). Breadboard T agrees with Eq. 12 to
  3e-16 and with Eq. 12·e^{−z} to 1e-15; T → −1.25 = −1/r as Re z → −∞ (§4). The paper plots
  Im z increasing downward; here it increases upward.
- **Fig. 6** (`fig6_example2_polezero.png`): reproduced, with the paper's contours. The 16 poles
  and zeros in Re ∈ [−3, 3], |Im| ≤ 200 sit where the paper shows them. A second panel shows the
  far family at Re ≈ −35.4, which the paper's figure leaves out.
- **Fig. 8** (`fig8_example1_potapov.png`): reproduced. Orders 9, 15, 19 are all poles with
  |Im p| ≤ 45, 80, 100, which gives exactly those counts. As in the paper, each model follows T up
  to its last pole and then goes flat (order 9 leaves T after ω ≈ 45, order 15 after ≈ 80). Max
  ‖ΔT‖ within half the band: 0.073 (order 9, ω ≤ 22), 0.083 (15, ω ≤ 40), 0.081 (19, ω ≤ 50).
  One difference: the real pole p = −0.451 gives a resonance of width ~0.9 at ω = 0 ([0,0] dips
  to 0, [0,1] rises to 1 at ω → 0). It is in the exact T and in the models. The paper's curves
  start at ω = 0 with |T01| ≈ 0.2, which looks like a coarse frequency grid that misses it
  (not checked).
- **Fig. 8, convergence** (`fig8_convergence_vs_modes.png`): extra figure, residual vs M (table above).
- **Fig. 10** (`fig10_example2_potapov.png`): reproduced. Orders 4, 6, 8, 10 approach
  "T with feedforward removed" = T F⁻¹ and not T; the norms of T and T F⁻¹ coincide, the phases of
  the In1 column differ, as in the paper. Max ‖T F⁻¹ − T_M‖ for ω ≤ 30: 0.92, 0.86, 0.23, 0.20
  for orders 4, 6, 8, 10; adding the far pair (order 8) is the step that helps.
- **Fig. 12** (`fig12_fabry_perot_time_domain.png`): reproduced. The FP Potapov model with 1, 3, …,
  11 modes is built as an SLH, converted with SLHQS `QuantumStateSpace` (quadrature basis), and
  simulated with ControlSystemsBase `lsim` for a unit coherent step into port 0. The grey staircase
  is the exact delay-network response (time stepping of x(t) = M1 x(t−τ) + M2 u(t)). Mean
  |Δ|y|| over t ∈ [0, 50]: 0.020, 0.011, 0.0074, 0.0058, 0.0048, 0.0041 for 1…11 modes; the
  maximum stays 0.10 because a finite model cannot follow the jumps. The steady state |y| =
  (0.005, 0.995) at t = 50 matches the exact value. The shapes match the paper panel by panel
  (1 mode: smooth exponential, starting at 1.0; 11 modes: steps every 2 time units).
- **Fig. 14** (`fig14_example1_pade.png`): reproduced. Each delay replaced by a diagonal Padé
  approximant with order roughly proportional to its duration (Appendix D). Per-delay orders
  [1,3,1,3], [2,6,2,4], [3,7,3,5] (8, 14, 18 states) for the paper's "9, 15, 19"; the paper does not
  give its per-delay orders. Distance from each exact pole with 0 ≤ Im p ≤ 50 to the nearest Padé
  pole: up to 13.6 (8 states), 3.4 (14), 0.42 (18), against 6e-14 for the Potapov model. The
  peaks move as in the paper's figure.
- Figs. 7 and 13 (`fig7_coupled_cavity_diagram.png`, `fig13_fabry_perot_diagram.png`): Breadboard
  renders of the `CoupledCavity` and `FP` models. These are the topologies, not the paper's
  drawings: no labels, symmetric delays only (see package notes).
- Not reproduced: Figs. 1, 2, 4, 5, 9, 11 are schematics.

## Verification

- SLHQS vs independent constructions, order-9 Example 1 model, ω ∈ [0, 100]: SLHQS transfer function
  vs the plain product U B_9⋯B_1: 2.3e-14. vs a hand ABCD cascade of the paper's Eq. 42 realization
  (`stages_abcd`): 2.3e-14. Series-product SLH vs SLHQS `concatenate` + `feedbackreduce` SLH:
  4.1e-14. Unitarity ‖T†T − I‖: 2.8e-14.
- Pole count by the argument principle (table above) agrees with the root finder.
- Model vs exact: residual table and figure above; Breadboard's T is itself the paper's closed form
  (Breadboard test suite compares it with the FP closed form; Eq. 12 checked here to 3e-16).
- Padé: my per-delay Padé state space vs Breadboard `pade(sys; order = 3)`: 1.9e-14.
- Time domain: SLHQS `lsim` vs exact delay stepping (Fig. 12 numbers above).
- The paper's eigenvector recipe for v (§6.2): taking v as the eigenvector of the residue with nonzero eigenvalue, instead of its row space, still gives a unitary product (2.3e-15) but a worse model: max ‖ΔT‖ for ω ≤ 50 is 0.170 at M = 19, against 0.081 with the row space. On the input side that eigenvector is T̃(p)v, not v (`potapov.jl`, `potapov_stages` docstring).

## Package notes

### Hand-off between the packages

Breadboard's `ScatteringSystem` (`Breadboard/src/network.jl:30`) carries exactly what is needed:
`M1..M4`, `delays`, axis names `x, u, y`. `sys(z)` evaluates T at any complex z
(`freq_response.jl:23`), which serves root polishing, residues and complex-plane plots. What SLHQS
needs is an `SLH` with numeric S, L, H on Fock subspaces. Everything between (poles, null vectors,
Potapov vectors, U, series product) is in `potapov.jl` and `bridge.jl`, about 300 lines.
`delay_to_slh(sys; T0, ωmax, side)` (`bridge.jl:100`) is a prototype of a built-in bridge.
It would need, inside a package: a pole finder for non-commensurate delays (argument-principle
contour search, §6.1) in addition to the commensurate polynomial route used here; multiplicity and
rank > 1 projectors; a choice of extraction side; the singular-term separation of §8.4; and the
far pole families (Example 2), which a near-axis contour misses.

### SLHQuantumSystems

Ranked by cost.

1. No delay or delay-network element and no rational/Potapov bridge. All of `potapov.jl` exists
   because of this. A `delay_to_slh`-like constructor (taking M1..M4 and delays) would remove it.
2. No series-product function. A Potapov model is a cascade of M two-port stages. With
   `concatenate` + `feedbackreduce` (`slh.jl:136`, `slh.jl:191`) that is 2(M−1)+2 connections;
   I wrote the series product by hand (`bridge.jl:60`, `potapov_slh_series`). Both give the same
   T (4e-14). A `series(G2, G1)` / `◁` would have been a few lines in the package.
3. No port renaming. After `feedbackreduce` the free ports are `m1_in1`, `U_out1`. I rebuilt the
   SLH with new port names through the constructor's `promoted = true` keyword (`slh.jl:29`;
   `bridge.jl:48`), which is internal. A `rename_ports(sys, old => new, ...)` would avoid it.
4. `QuantumStateSpace` of an all-numeric SLH returns `Complex{Num}` matrices (`Complex{Num}(6, 6)`
   for the order-3 model). `transfer_function` converts internally (`fresponse.jl:114`), but
   `eigvals`, `ss`, `lsim` need `substitute(q, Dict())` first (`abcd.jl:583`; `model.jl:99`,
   `model.jl:378`). Returning Float64/ComplexF64 matrices when there are no symbols would remove it.
5. Speed. First `delay_to_slh` call (series product, 9 modes): 24–37 s over two runs, mostly
   compilation; `concatenate` + `feedbackreduce` afterwards: 5–12 s. The SLHQS transfer function of a
   39-mode model took 8–10 s against 0.1 s for the plain product: `QuantumStateSpace` builds `Array{Any}`
   and simplifies each entry symbolically even when every coefficient is a number. A numeric fast
   path would let models of a few hundred modes go through SLHQS.
6. Nonlinear extension (paper §2, Conclusion). An SLH with a Kerr term χ a1†a1†a1a1 on a trapped
   mode builds fine, but `QuantumStateSpace` stops with "Op[m1_a', m1_a', m1_a, m1_a] term of the
   Hamiltonian is not quadratic" (`abcd.jl:345`), and SLHQS has no other dynamics (no master
   equation or QSDE export, e.g. to QuantumOptics). Not pursued further.
7. Small: `parameters(slh)` lists `m1_L, m2_L, m3_L` (the `OpticalMode` length, `subspace.jl`
   `parameter_suffixes`) although nothing uses them. Names may not contain `_`, and Breadboard port
   names can (`portname`, `bridge.jl:13`).

Worked well: numeric complex coefficients in L and H are accepted as they are; `feedbackreduce` and
the hand series product agree to 4e-14; ABCD eigenvalues equal the poles to 6e-14; the
annihilation-basis transfer function indexed by port name (`T["out1_a", "in1_a"]`) made the 2×2
comparison direct; the quadrature basis gives real matrices that `lsim` accepts.

### Breadboard

1. No pole finder, residues or Potapov factorization; the only rational approximation is Padé
   (`transformations/rationalize.jl:52`). These sit naturally next to `pade`, since they use only
   `ScatteringSystem` data.
2. `pade(sys; order)` uses one order for every delay (`rationalize.jl:52`). The paper's Fig. 14 uses
   orders proportional to the delays. I rebuilt the Padé state space with per-delay orders
   (`model.jl:184`, `pade_ss`); it matches `pade` at uniform order to 1.9e-14. A
   `order::Vector{Int}` (or an order per unit delay) would remove it.
3. The `@model` layer cannot express unequal per-direction delays on one segment
   (noted in `models/TabakExample1.jl:9`). Example 2 (Fig. 9) had to be typed in as raw M1..M4
   (`model.jl:229`), so it has no diagram and no component names.
4. No time-domain simulation of the exact delay network. I wrote a fixed-step update of
   x(t) = M1 x(t−τ) + M2 u(t) (`model.jl:356`, about 15 lines) as the Fig. 12 reference.
5. Diagram renderer: `render(compile(CoupledCavity), path)` and `render(compile(FP), path)` work
   first time, but the result has no labels (mirror names, ports, delays) and the drawing sits
   off-centre in the canvas. Raw `ScatteringSystem`s (Examples 1 and 2) cannot be drawn.
6. Worked well: `tabak_example_1()` reproduces Eqs. 26–28 verbatim; `build_network(FP; c = 1.0,
   overrides = ...)` gave the Fig. 12 cavity with no friction; `sys(z)` at complex z made the
   complex-plane plot, Newton polishing and residue checks one-liners.
