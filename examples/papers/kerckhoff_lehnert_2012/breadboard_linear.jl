# The linear (p ≪ 1) network as a Breadboard scattering network with propagation delays.
# Each TKC is a one-sided transmission-line cavity (coupling mirror + shorted end); the hybrid
# is a 50/50 beamsplitter; the 25 cm cables are delay lines with a static phase; the
# interconnection loss is an attenuator (a "mirror" with r = 0) passed twice.
# Units: time in ns, angular frequency in rad/ns, build_network(...; c = 1) so L is a delay in ns.
using Breadboard

const FSR_TKC = 12.8            # GHz, a λ/4 resonator at 6.4 GHz
const TC = 1 / FSR_TKC          # cavity round-trip time [ns]

@model TKCcav begin
    @component CPL = mirror(T = 0.0146)          # coupling capacitor; set from κ below
    @component SHORT = mirror(T = 0.0)           # shorted end, r = 1
    @space RES = CPL.f ~ SHORT.f @physics(L = 0.039, θ = 0.0)
    @port IN = CPL.b
    # SHORT.b is left unwired (terminates to vacuum). Exposing it as a port and leaving it
    # unwired in the parent fails: KeyError :env in Breadboard network.jl:78.
end

@model Multivibrator begin
    @component HY = beamsplitter(T = 0.5)
    @component ATT0 = mirror(T = 0.95)
    @component ATT1 = mirror(T = 0.95)
    @component TKC0 = tkccav()
    @component TKC1 = tkccav()
    @space CAB0 = HY.N ~ ATT0.f @physics(L = 1.3, θ = 0.0)
    @space CAB1 = HY.S ~ ATT1.f @physics(L = 1.3, θ = 0.0)
    @connect ATT0.b ~ TKC0.IN
    @connect ATT1.b ~ TKC1.IN
    @port IN0 = HY.W                 # In0 enters here, Out1 leaves here
    @port IN1 = HY.E                 # In1 enters here, Out0 leaves here
end

"""
    bb_multivibrator(; κ, f0, fref, τrt, ψ, η, fsr = FSR_TKC) → ScatteringSystem

κ: TKC field decay rate [rad/ns]; f0: TKC resonance [GHz]; fref: carrier of the sideband
axis [GHz]; τrt: cable round-trip delay [ns]; ψ: cable round-trip phase at fref [rad];
η: round-trip power transmission of a cable.
"""
function bb_multivibrator(; κ, f0, fref, τrt, ψ, η, fsr = FSR_TKC)
    Tc = 1 / fsr
    r = exp(-κ * Tc)                     # energy decay 2κ = -ln(r²)/Tc
    θc = π * (f0 - fref) * Tc            # resonance at sideband 2π(f0 - fref): 2θc = ω Tc
    att = Dict("T" => sqrt(η), "r" => 0.0)
    cav = Dict("CPL" => Dict("T" => 1 - r^2), "RES" => Dict("L" => Tc / 2, "θ" => θc))
    ovr = Dict("ATT0" => att, "ATT1" => att, "TKC0" => cav, "TKC1" => cav,
        "CAB0" => Dict("L" => τrt / 2, "θ" => ψ / 2), "CAB1" => Dict("L" => τrt / 2, "θ" => ψ / 2))
    return build_network(Multivibrator; overrides = ovr, c = 1.0)
end
