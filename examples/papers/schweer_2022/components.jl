# SLH components for the cascaded CQNC force sensor, and the two cascade orders.
#
# OMS (Eq. 1): cavity mode `cav` (detuning Δ, input coupling κin, intracavity loss κloss) and a
#   mechanical oscillator `m` on a PhaseSpace, x and p normalised to the zero-point width,
#   H = Δ c†c + ωm/2 (x² + p²) + g x (c + c†)/√2   [= g x_m x_om, Eq. 1].
#   Mechanical damping: the paper damps p only (Eq. 2b, ṗ = … − γm p + √γm F). No Lindblad L gives
#   that (a damping L = √γ b damps x and p by γ/2 each), so by default the SLH has no mechanical port
#   and `numeric` adds −γm to the (m_p, m_p) entry of A. With `markov = true` the OMS gets a Markov
#   bath port `mbath`, L = √γm (x + ip)/√2, instead (Section 3 compares the two).
#   The force F (signal + thermal) is a state input on m_p with weight √γm: transfer_function's
#   state columns (T[out, :oms_m_p]) give it without a port.
# NMO (Eq. 3): meter mode `c` (Δc, κcin, κcloss) and ancilla `a` (Δa, total linewidth κa, all of it
#   lost to a bath port `abath`, as in Eq. B11c), H = Δc c†c + Δa a†a + gBS(a c† + a† c) + gDC(a c + a† c†).
# Loss (Eq. 37): a two-port beam splitter with no modes, out = √η in − √(1−η) vac.

function oms_slh(; markov = false)
    subs = [OpticalMode("cav"), MechanicalMode("m", PhaseSpace)]
    c, = operators(subs, "cav")
    x, p = operators(subs, "m")
    @variables ωm γm g Δ κin κloss
    H = Δ * c' * c + ωm / 2 * (x^2 + p^2) + g / sqrt(2) * x * (c + c')
    L = [sqrt(κin) * c, sqrt(κloss) * c]
    ins, outs = ["in", "loss"], ["out", "lossout"]
    if markov
        push!(L, sqrt(γm / 2) * (x + im * p))
        push!(ins, "mbath"); push!(outs, "mbathout")
    end
    n = length(L)
    return SLH("oms", subs, ins, outs, Matrix{Int}(I, n, n), L, H)
end

function nmo_slh()
    subs = [OpticalMode("c"), OpticalMode("a")]
    c, = operators(subs, "c")
    a, = operators(subs, "a")
    @variables Δc Δa gBS gDC κcin κcloss κa
    H = Δc * c' * c + Δa * a' * a + gBS * (a * c' + a' * c) + gDC * (a * c + a' * c')
    return SLH("nmo", subs, ["in", "loss", "abath"], ["out", "lossout", "abathout"],
        Matrix{Int}(I, 3, 3), [sqrt(κcin) * c, sqrt(κcloss) * c, sqrt(κa) * a], H)
end

function loss_slh(name)
    @variables η
    return SLH(name, Subspace[], ["in", "vac"], ["out", "dump"],
        [sqrt(η) -sqrt(1 - η); sqrt(1 - η) sqrt(η)], [0, 0], 0)
end

# The integrated setup of Wimmer et al. 2014 (Fig. 6): ancilla and mechanics couple to one cavity mode
function integrated_slh()
    subs = [OpticalMode("cav"), MechanicalMode("m", PhaseSpace), OpticalMode("a")]
    c, = operators(subs, "cav")
    x, p = operators(subs, "m")
    a, = operators(subs, "a")
    @variables ωm g Δ κin κloss Δa gBS gDC κa
    H = Δ * c' * c + ωm / 2 * (x^2 + p^2) + g / sqrt(2) * x * (c + c') +
        Δa * a' * a + gBS * (a * c' + a' * c) + gDC * (a * c + a' * c')
    return SLH("int", subs, ["in", "loss", "abath"], ["out", "lossout", "abathout"],
        Matrix{Int}(I, 3, 3), [sqrt(κin) * c, sqrt(κloss) * c, sqrt(κa) * a], H)
end

# The cascade. Both orders are the same four systems; only the connection list differs.
const CONNECTIONS = Dict(
    :nmo_oms => ["nmo_out" => "prop_in", "prop_out" => "oms_in", "oms_out" => "det_in"],
    :oms_nmo => ["oms_out" => "prop_in", "prop_out" => "nmo_in", "nmo_out" => "det_in"],
)

function cascade_slh(order; markov = false)
    order == :integrated && return feedbackreduce(
        concatenate("cqnc", integrated_slh(), loss_slh("det")), "int_out" => "det_in")
    sys = concatenate("cqnc", nmo_slh(), loss_slh("prop"), oms_slh(; markov), loss_slh("det"))
    return feedbackreduce(sys, CONNECTIONS[order]...)
end
cascade(order; markov = false) = QuantumStateSpace(cascade_slh(order; markov))

# Substitute parameters given by their (promoted) names, e.g. "oms_g" => 1.0. SLHQS's substitute
# needs the Num objects themselves, so they are looked up in parameters(Q). Then add the viscous
# damping −γm on the mechanical momentum when the model has no mechanical bath port.
function numeric(Q, pars::AbstractDict{String})
    byname = Dict(string(v) => v for v in parameters(Q))
    rules = Dict{Num, Float64}()
    for (k, v) in pars
        haskey(byname, k) && (rules[byname[k]] = v)
    end
    used = Set(string(v) for M in (Q.A, Q.B, Q.C, Q.D) for x in M
               for v in Symbolics.get_variables(SLHQuantumSystems.flattencomplex(x)))
    missing_ = setdiff(used, keys(pars))
    isempty(missing_) || error("no value for $(collect(missing_))")
    Qn = substitute(Q, rules)
    if !any(endswith("mbath"), input_ports(Q))
        A = copy(Qn.A)
        k = findfirst(n -> endswith(string(n), "m_p"), state_names(Qn))
        A[k, k] -= pars[mechname(Q) * "_γm"]
        Qn = QuantumStateSpace(Qn.name, Qn.subspaces, Qn.inputs, Qn.outputs, A, Qn.B, Qn.C, Qn.D,
            Qn.timeevol, Qn.basis)
    end
    return Qn
end
mechname(Q) = any(startswith("oms_"), input_ports(Q)) ? "oms" : "int"

# ── Parameter sets ───────────────────────────────────────────────────────────
# Keys are promoted names. `cqnc_params` covers both cascade orders (unused keys are ignored).
#   κa, Δa       ancilla linewidth and detuning
#   g            optomechanical coupling;  ga = √δ g is the NMO coupling, gBS + gDC = ga
#   Δκ           κc = Δκ κom (the paper's Δ in Eq. 32)
#   gr           (gBS − gDC)/(gBS + gDC), Eq. 43
#   ηc, ηom      escape efficiencies (Eq. 40);  ηprop, ηdet  propagation and detection efficiency
function cqnc_params(; ωm = 1.0, γm = 1e-3, κom = 10.0, g = 1.0, κa = γm, Δa = -ωm,
        δ = 1.0, Δκ = 1.0, gr = 0.0, ηc = 1.0, ηom = 1.0, ηprop = 1.0, ηdet = 1.0)
    κc = Δκ * κom
    ga = sqrt(δ) * g
    return Dict{String, Float64}(
        "oms_ωm" => ωm, "oms_γm" => γm, "oms_g" => g, "oms_Δ" => 0.0,
        "oms_κin" => ηom * κom, "oms_κloss" => (1 - ηom) * κom,
        "nmo_Δc" => 0.0, "nmo_Δa" => Δa, "nmo_κa" => κa,
        "nmo_gBS" => ga * (1 + gr) / 2, "nmo_gDC" => ga * (1 - gr) / 2,
        "nmo_κcin" => ηc * κc, "nmo_κcloss" => (1 - ηc) * κc,
        "prop_η" => ηprop, "det_η" => ηdet,
    )
end

# Table I (Figs. 2–5): ωm = 1, γm = 1e-3, κom = 10; matched NMO by default
table1(; kw...) = cqnc_params(; ωm = 1.0, γm = 1e-3, κom = 10.0, kw...)

# Table II (Fig. 6). gBS = 1.01 g/2, gDC = 0.97 g/2, so ga = gBS + gDC = 0.99 g and gr = 0.02/1.98.
function table2()
    κc = 4.0
    p = cqnc_params(; ωm = 1.0, γm = 1e-8, κom = 0.99κc, g = 1.0, κa = 0.4, Δa = -0.99,
        Δκ = 1 / 0.99, ηc = 0.9, ηom = 0.9, ηprop = 0.97, ηdet = 0.97)
    p["nmo_gBS"] = 1.01 / 2
    p["nmo_gDC"] = 0.97 / 2
    return p
end

# The integrated setup with the Table II values, in a single cavity of linewidth κom and escape
# efficiency 0.9 (an assumption: the paper does not list the integrated setup's parameters)
function table2_integrated()
    t = table2()
    κ = t["oms_κin"] + t["oms_κloss"]
    return Dict{String, Float64}(
        "int_ωm" => 1.0, "int_γm" => t["oms_γm"], "int_g" => t["oms_g"], "int_Δ" => 0.0,
        "int_κin" => 0.9κ, "int_κloss" => 0.1κ, "int_Δa" => t["nmo_Δa"], "int_κa" => t["nmo_κa"],
        "int_gBS" => t["nmo_gBS"], "int_gDC" => t["nmo_gDC"], "det_η" => t["det_η"],
    )
end
