# Integration of the network mean-field equations (OrdinaryDiffEqTsit5).
using OrdinaryDiffEqTsit5

# Normalised units of supplement Eq. (14): κ = 1/√3, Δ = 0.69, χ = -4κ²/(3√3); |α|² is the drive
# power in units of the critical power Pc. One unit of time is 1/U with U = κ_phys/κ.
const κn = 1 / sqrt(3)
const Δn = 0.69
const χn = -4κn^2 / (3sqrt(3))
const κphys = 2π * 15e6                 # field decay rate [rad/s], paper p. 1
const U = κphys / κn                    # [rad/s] per normalised unit of angular frequency
const MHz_per_unit = U / 2π / 1e6       # a frequency of 1/(2π) normalised units in MHz

"""
    Integrator(f; out0, out1)

Wraps the compiled mean-field function `f(z, α) → (dz, outs)` from `numeric_meanfield`.
`out0`, `out1` are the indices of Out0 and Out1 in the outputs of the network.
"""
struct Integrator{F}
    f::F
    out0::Int
    out1::Int
end

function rhs!(du, u, (I, αfun), t)
    z = (complex(u[1], u[3]), complex(u[2], u[4]))
    dz, _ = I.f(collect(z), αfun(t))
    du[1], du[2], du[3], du[4] = real(dz[1]), real(dz[2]), imag(dz[1]), imag(dz[2])
    return nothing
end

"""
    run(I, αfun, tspan; z0 = zeros(2), saveat) → (t, z, P0, P1)

Integrate with drive amplitudes αfun(t) = [α0, α1]; returns the mode amplitudes and the
output powers |⟨A_out0⟩|², |⟨A_out1⟩|² (units of Pc) at `saveat`.
"""
function run(I::Integrator, αfun, tspan; z0 = zeros(ComplexF64, 2), saveat, reltol = 1e-8, abstol = 1e-10)
    u0 = [real.(z0); imag.(z0)]
    prob = ODEProblem(rhs!, u0, tspan, (I, αfun))
    sol = solve(prob, Tsit5(); saveat, reltol, abstol, maxiters = 10^8)
    z = [complex.(u[1:2], u[3:4]) for u in sol.u]
    outs = [I.f(zi, αfun(t))[2] for (zi, t) in zip(z, sol.t)]
    P0 = [abs2(o[I.out0]) for o in outs]
    P1 = [abs2(o[I.out1]) for o in outs]
    return sol.t, z, P0, P1
end

# Steady state at constant drive α, continued from z0
function settle(I::Integrator, α, z0; T = 400.0)
    t, z, P0, P1 = run(I, _ -> α, (0.0, T); z0, saveat = [T])
    return z[end], P0[end], P1[end]
end
