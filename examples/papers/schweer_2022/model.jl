# Schweer, Steinmeyer, Hammerer & Heurs, PRA 106, 033520 (2022):
# all-optical coherent quantum-noise cancellation (CQNC) in cascaded optomechanical systems.
#
# Run from the project root:  julia --project=examples/papers examples/papers/schweer_2022/model.jl
#
# Units: every frequency is in units of ωm (the mechanical frequency), so ωm = 1.
# SLHQuantumSystems conventions: L = √κ a with κ the energy decay rate (FWHM), as in the paper;
# quadratures x = (a+a†)/√2, p = i(a†−a)/√2, as in the paper; out = in + L, where the paper uses
# out = L − in (Eqs. 5–6). That sign flips every output field and does not change any spectral density.

using SLHQuantumSystems
using SecondQuantizedAlgebra
using Symbolics
using LinearAlgebra
using CairoMakie
using Printf

const HERE = @__DIR__
const FIGDIR = joinpath(HERE, "figures")
mkpath(FIGDIR)
include(joinpath(HERE, "components.jl"))   # SLH components and the cascade
include(joinpath(HERE, "noise.jl"))        # force-noise spectral density, closed forms, Appendix-B check

const T0 = time()
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)

# ─────────────────────────────────────────────────────────────────────────────
section("1. Subsystems: H, L, S and ABCD")
# ─────────────────────────────────────────────────────────────────────────────

oms = oms_slh()
nmo = nmo_slh()
println("OMS  H = ", oms.H)
println("OMS  L = ", oms.L, "   S = I(", length(oms.L), ")   ports ", oms.inputs)
println("NMO  H = ", nmo.H)
println("NMO  L = ", nmo.L, "   S = I(", length(nmo.L), ")   ports ", nmo.inputs)
println("loss S = ", loss_slh("prop").S)

qoms = QuantumStateSpace(oms)
qnmo = QuantumStateSpace(nmo)
println("\nOMS states ", state_names(qoms), "  inputs ", input_names(qoms))
println("OMS A (the mechanical damping −γm on m_p is added to A after this; see components.jl):")
display(qoms.A)
println("OMS B:"); display(qoms.B)
println("NMO states ", state_names(qnmo))
println("NMO A:"); display(qnmo.A)
println("NMO B:"); display(qnmo.B)

# Symbolic I/O relations of the OMS alone, compared with Eq. (7)
@variables s
Tsym = transfer_function(qoms, s)
println("\nOMS symbolic out_p ← in_x  (Eq. 7 back-action term):")
println("  ", simplify(Tsym["out_p", "in_x"]))
println("OMS symbolic out_x ← in_x:")
println("  ", simplify(Tsym["out_x", "in_x"]))

# ─────────────────────────────────────────────────────────────────────────────
section("2. Cascades: one code path, two connection lists")
# ─────────────────────────────────────────────────────────────────────────────

t = time()
Q_no = cascade(:nmo_oms)       # NMO → loss → OMS → detection loss
Q_on = cascade(:oms_nmo)       # OMS → loss → NMO → detection loss
@printf("both cascades (SLH concatenate + feedbackreduce + QuantumStateSpace): %.1f s\n", time() - t)
for (lab, Q) in (("NMO→OMS", Q_no), ("OMS→NMO", Q_on))
    println("\n$lab  states ", state_names(Q))
    println("$lab  inputs ", input_ports(Q), "  outputs ", output_ports(Q))
end
println("\nNMO→OMS series-product Hamiltonian (Combes eq. 61; the cross term is the cascade coupling):")
println(cascade_slh(:nmo_oms).H)
println("\nNMO→OMS A, coupling block d(OMS cavity)/d(NMO meter):")
iN = findall(n -> startswith(string(n), "nmo_c"), state_names(Q_no))
iO = findall(n -> startswith(string(n), "oms_cav"), state_names(Q_no))
display(Q_no.A[iO, iN])
println("OMS→NMO A, coupling block d(NMO meter)/d(OMS cavity):")
display(Q_on.A[iN, iO])

# ─────────────────────────────────────────────────────────────────────────────
section("3. Verification")
# ─────────────────────────────────────────────────────────────────────────────

run_verification(qoms, Q_no, Q_on)

# ─────────────────────────────────────────────────────────────────────────────
section("4. Figures")
# ─────────────────────────────────────────────────────────────────────────────

include(joinpath(HERE, "figures.jl"))
make_figures(Q_no, Q_on)

@printf("\nTotal run time %.0f s\n", time() - T0)
