# SLHQS construction of the squeezer, the loss elements and the interferometer.

using SLHQuantumSystems, SecondQuantizedAlgebra, Symbolics, LinearAlgebra

"""
The interferometer differential mode as a coupled cavity with a free test mass:
modes `arm` (arm cavity, differential), `src` (signal-recycling cavity), and the DARM
coordinate `tm` on a PhaseSpace, in units of x0 (see params.jl).

H = Δs b†b + i g (a†b - b†a) + p²/2 - Gx x (a + a†)
L = [√κs b, √κla a, √κls b]  (ports: srm, larm, lsrc)
"""
function ifo_slh()
    subs = [OpticalMode("arm"), OpticalMode("src"), MechanicalMode("tm", PhaseSpace)]
    a, = operators(subs, "arm")
    b, = operators(subs, "src")
    x, p = operators(subs, "tm")
    @variables g κs Δs κla κls Gx
    H = Δs * b' * b + im * g * (a' * b - b' * a) + p^2 / 2 - Gx * x * (a + a')
    L = [sqrt(κs) * b, sqrt(κla) * a, sqrt(κls) * b]
    S = [1 0 0; 0 1 0; 0 0 1]
    ports = ["srm", "larm", "lsrc"]
    return SLH("ifo", subs, ports, ports, S, L, H)
end

"A lossless beamsplitter used as a loss of power transmission η (port 2 couples in vacuum)."
function loss_slh(name)
    @variables η
    S = [sqrt(η) sqrt(1 - η); -sqrt(1 - η) sqrt(η)]
    return SLH(name, Subspace[], ["in1", "in2"], ["out1", "out2"], S, [0, 0], 0)
end

"A phase shifter e^{iφ}: rotates the quadratures by R(φ), the squeezing angle."
function phase_slh(name)
    @variables φ
    return SLH(name, Subspace[], ["in"], ["out"], [cos(φ) + im * sin(φ)], [0], 0)
end

"Squeezer → phase → injection loss → interferometer → readout loss."
function full_slh()
    sys = concatenate("ligo", squeezing_cavity("sqz"), phase_slh("ps"), loss_slh("inj"), ifo_slh(), loss_slh("ro"))
    return feedbackreduce(sys,
        "sqz_out" => "ps_in",
        "ps_out" => "inj_in1",
        "inj_out1" => "ifo_srm",
        "ifo_srm" => "ro_in1")
end

"Injection loss → interferometer → readout loss, without the squeezer: gives the vector m."
function io_slh()
    sys = concatenate("io", loss_slh("inj"), ifo_slh(), loss_slh("ro"))
    return feedbackreduce(sys, "inj_out1" => "ifo_srm", "ifo_srm" => "ro_in1")
end

# Substitution by name. Parameters of a composite are promoted Symbolics variables
# ("ifo_g", "sqz_κ", ...); look them up by their printed name.
function subsby(qss, values::Dict{String, <:Real})
    params = Dict(string(p) => p for p in parameters(qss))
    d = Dict{Any, Any}()
    for (k, v) in values
        haskey(params, k) || continue      # e.g. a value for a parameter absent in this subsystem
        d[params[k]] = v
    end
    # subspace parameters (the length L of an OpticalMode, the mass m of a MechanicalMode) are
    # listed by parameters() but do not enter H or L here
    issubparam(k) = k in ("L", "m") || endswith(k, "_L") || endswith(k, "_m")
    missingp = [k for k in keys(params) if !haskey(values, k) && !issubparam(k)]
    isempty(missingp) || error("no value for $(missingp)")
    return substitute(qss, d)
end

function value_dict(site; ζ = 0.0, φ = 0.0, squeeze = true, kw...)
    v = slh_values(site; kw...)
    ηI = (1 - site.ΛIO) / ηO_ASSUMED
    y = squeeze ? gain_from_e2r(site.e2r) : 0.0
    d = Dict{String, Float64}()
    for pre in ("ifo_", "")
        d[pre * "g"] = v.g; d[pre * "κs"] = v.κs; d[pre * "Δs"] = v.Δs
        d[pre * "Gx"] = v.Gx; d[pre * "κla"] = v.κla; d[pre * "κls"] = v.κls
    end
    d["inj_η"] = ηI; d["ro_η"] = ηO_ASSUMED
    d["sqz_κ"] = κOPO; d["sqz_ϵ"] = y * κOPO / 2   # threshold ϵ_th = κ/2 (checked in model.jl)
    d["ps_φ"] = φ
    return d
end

"Readout combination of output quadratures, v(ζ) = [sin ζ, cos ζ] on (x, p) = (q, p) (Eq. 28)."
readout(T, port, col, ζ) = sind(ζ) .* T[port * "_x", col] .+ cosd(ζ) .* T[port * "_p", col]
