# Breadboard: the dual-recycled Fabry-Perot Michelson (src/models/DRFPMI.jl) with propagation
# delays, used for the optical response of the dark port (no radiation pressure: Breadboard
# has no mechanics). Compared with the SLHQS two-mode reduction.

using Breadboard

"""
DRFPMI with LIGO's mirrors. φSRC is the one-way SRC phase added to the propagation (the `θ`
of the SRC linear space). With the default sign conventions of Breadboard's mirror and
beamsplitter, θ = 0 makes the SRC resonant for the dark-port sidebands (signal recycling,
a narrow ~5 Hz response); θ = π/2 gives resonant sideband extraction as in LIGO.
"""
function drfpmi(site; φSRC = π / 2, ETM_T = 0.0, field = OpticalField{()}())
    schnupp = (4.85 + 4.90) / 2
    ov = Dict(
        "XARM" => Dict("ITM" => Dict("T" => site.Ta), "ETM" => Dict("T" => ETM_T), "CAV" => Dict("L" => site.La)),
        "YARM" => Dict("ITM" => Dict("T" => site.Ta), "ETM" => Dict("T" => ETM_T), "CAV" => Dict("L" => site.La)),
        "SRM" => Dict("T" => site.Ts),
        "SRC" => Dict("L" => site.Ls - schnupp, "θ" => φSRC),
    )
    return build_network(DRFPMI; overrides = ov, field)
end

"Arm and SRC bandwidths from mirror transmissions, Eq. (60)-(61)."
function bandwidths(site)
    ua = 1 - sqrt(1 - site.Ta); us = 1 - sqrt(1 - site.Ts)
    γA = c0 * ua / (2 * site.La) * (2 - us) / us
    γS = c0 * us / (2 * site.Ls)
    return γA, γS
end

"Two-photon 2×2 dark-port reflection from Breadboard at the angular frequencies ω."
function bb_HR(sys, ω)
    G = freqresp(sys, ω)
    iAS = findfirst(==(Symbol("AS.q")), sys.u)
    oAS = findfirst(==(Symbol("AS.q")), sys.y)
    return [G[oAS:oAS+1, iAS:iAS+1, k] for k in eachindex(ω)]
end
