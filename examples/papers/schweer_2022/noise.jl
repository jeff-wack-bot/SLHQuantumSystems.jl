# Force-noise spectral density from a numeric QuantumStateSpace, the paper's closed forms, and an
# independent implementation of the paper's Appendix B (plain matrices, no SLHQS).

# ── Added force noise (Eq. 12, Appendix B) ───────────────────────────────────
# S_F = S_pp(noise) / |T_pF|², with T_pF = √γm × T[det_out_p, m_p] the response of the detected phase
# quadrature to the scaled force F, and S_pp the output phase noise from the vacuum inputs (½ in
# each quadrature). Thermal force: the paper adds nth = kT/ħωm to S_F (it enters like the signal).
# In the Markov-bath variant the thermal noise enters through the mechanical port instead, with
# (nth + ½) per quadrature when `mechnoise = true`; the paper's Figs. 2–5 neglect it (`false`).
function force_noise(Qn, ω, γm; nth = 0.0, mechnoise = false, out = "det_out_p")
    T = transfer_function(Qn, ω)
    mech = Symbol(mechname(Qn) * "_m_p")
    sig = abs2.(sqrt(γm) .* T[out, mech])
    noise = zeros(length(ω))
    markov = false
    for j in input_names(Qn)
        if occursin("mbath", j)
            markov = true
            mechnoise || continue
            noise .+= (nth + 0.5) .* abs2.(T[out, j])
        else
            noise .+= 0.5 .* abs2.(T[out, j])
        end
    end
    return noise ./ sig .+ (markov ? 0.0 : nth)
end

isstable(Qn) = maximum(real, eigvals(Matrix{Float64}(Qn.A))) < 0

# Minimum of S_F over the coupling g at each frequency (the curves of Figs. 2, 3, 5 use the optimal
# measurement strength at each frequency, Eqs. 30, 35, 36). `pars(g)` returns the parameter Dict.
# With `stable_only = false` the formal frequency-domain expression is minimised also over couplings
# for which A has eigenvalues with positive real part (where it is not a stationary spectrum).
# Grid search in log g, refined by a parabola through the three points around the minimum.
function optimal_envelope(Q, pars, ω, γm; gs = 10 .^ range(-2.5, 6; length = 256), stable_only = true, kw...)
    Smat = fill(Inf, length(gs), length(ω))
    nunstable = 0
    for (i, g) in enumerate(gs)
        Qn = numeric(Q, pars(g))
        if !isstable(Qn)
            nunstable += 1
            stable_only && continue
        end
        Smat[i, :] = force_noise(Qn, ω, γm; kw...)
    end
    lg = log.(gs)
    Smin = similar(ω); gopt = similar(ω); edge = 0
    for k in eachindex(ω)
        col = log.(Smat[:, k])
        i = argmin(col)
        if 1 < i < length(gs) && all(isfinite, col[i-1:i+1])
            y1, y2, y3 = col[i-1:i+1]
            h = lg[i+1] - lg[i]
            den = y1 - 2y2 + y3
            dx = den > 0 ? clamp(h * (y1 - y3) / (2den), -h, h) : 0.0
            Smin[k] = exp(y2 - (y1 - y3) * dx / (4h))
            gopt[k] = exp(lg[i] + dx)
        else
            Smin[k] = exp(col[i]); gopt[k] = gs[i]; edge += 1
        end
    end
    return (; S = Smin, g = gopt, nunstable, edge)
end

# ── Closed forms (Eqs. 8, 9, 14, 15, 18–21, 26) ──────────────────────────────
χm(ω; ωm = 1.0, γm) = ωm / ((ω^2 - ωm^2) - im * γm * ω)
χa(ω; Δa, κa) = Δa / ((ω^2 - Δa^2 - κa^2 / 4) - im * κa * ω)
χcav(ω, κ) = 1 / (im * ω + κ / 2)
Gmeas(ω, g, κ) = g^2 * κ * abs2(χcav(ω, κ))
S_SQL(ω; γm, ωm = 1.0) = 1 / (γm * abs(χm(ω; ωm, γm)))
S_CQNC(ω; γm, ωm = 1.0) = ((ω^2 + γm^2 / 4) / ωm^2 + 1) / 2

# Eq. (13): the OMS alone
S_eq13(ω; g, κom, γm, nth = 0.0) =
    (G = Gmeas(ω, g, κom); X = abs2(χm(ω; γm)); nth + 1 / (2G * γm * X) + G / (2γm))

# Eq. (20): the lossless cascade with gBS = gDC = ga/2 and resonant cavities, either order
function S_eq20(ω; g, ga, κom, κc, κa, Δa, γm)
    G, Ga = Gmeas(ω, g, κom), Gmeas(ω, ga, κc)
    cm, ca = χm(ω; γm), χa(ω; Δa, κa)
    den = 2G * γm * abs2(cm)
    return 1 / den + (Ga^2 * abs2(ca) + G^2 * abs2(cm) + 2G * Ga * real(cm * conj(ca))) / den +
           Ga * κa * abs2(ca) / den * ((ω^2 + κa^2 / 4) / Δa^2 + 1)
end

# ── Appendix B, implemented independently ────────────────────────────────────
# Each subsystem: drift M, input matrix Kin (n×2) and bath matrix Kb (n×nb), Eqs. (B10), (B11);
# output x_out = Kinᵀ x − x_in (Eq. B1). The force F is the last bath column of the OMS.
function appB_oms(p)
    κ = p["oms_κin"] + p["oms_κloss"]; g = p["oms_g"]; γ = p["oms_γm"]; ωm = p["oms_ωm"]; Δ = p["oms_Δ"]
    M = [-κ/2 Δ 0 0; -Δ -κ/2 -g 0; 0 0 0 ωm; -g 0 -ωm -γ]
    ki, kb = sqrt(p["oms_κin"]), sqrt(p["oms_κloss"])
    Kin = [ki 0; 0 ki; 0 0; 0 0]
    Kb = [kb 0 0; 0 kb 0; 0 0 0; 0 0 sqrt(γ)]
    return M, Kin, Kb
end
function appB_nmo(p)
    κc = p["nmo_κcin"] + p["nmo_κcloss"]; κa = p["nmo_κa"]; Δc = p["nmo_Δc"]; Δa = p["nmo_Δa"]
    gm, gp = p["nmo_gBS"] - p["nmo_gDC"], p["nmo_gBS"] + p["nmo_gDC"]
    M = [-κc/2 Δc 0 gm; -Δc -κc/2 -gp 0; 0 gm -κa/2 Δa; -gp 0 -Δa -κa/2]
    ki, kb, ka = sqrt(p["nmo_κcin"]), sqrt(p["nmo_κcloss"]), sqrt(κa)
    Kin = [ki 0; 0 ki; 0 0; 0 0]
    Kb = [kb 0 0 0; 0 kb 0 0; 0 0 ka 0; 0 0 0 ka]
    return M, Kin, Kb
end
function appB_int(p)
    κ = p["int_κin"] + p["int_κloss"]; g = p["int_g"]; γ = p["int_γm"]; Δa = p["int_Δa"]; κa = p["int_κa"]
    gm, gp = p["int_gBS"] - p["int_gDC"], p["int_gBS"] + p["int_gDC"]
    # states (x_c, p_c, x_m, p_m, x_a, p_a)
    M = [-κ/2 0 0 0 0 gm; 0 -κ/2 -g 0 -gp 0; 0 0 0 1 0 0; -g 0 -1 -γ 0 0;
         0 gm 0 0 -κa/2 Δa; -gp 0 0 0 -Δa -κa/2]
    ki, kb, ka = sqrt(p["int_κin"]), sqrt(p["int_κloss"]), sqrt(κa)
    Kin = zeros(6, 2); Kin[1, 1] = Kin[2, 2] = ki
    Kb = zeros(6, 5); Kb[1, 1] = Kb[2, 2] = kb; Kb[5, 3] = Kb[6, 4] = ka; Kb[4, 5] = sqrt(γ)
    return M, Kin, Kb
end
function appB_T(sysm, ω)
    M, Kin, Kb = sysm
    R = inv(im * ω * I - M)
    return Kin' * R * Kin - I, Kin' * R * Kb
end

# S_F at the detected phase quadrature for order ∈ (:nmo_oms, :oms_nmo, :integrated)
function appB_SF(order, p, ω; nth = 0.0)
    ηd = p["det_η"]
    map(ω) do w
        if order == :integrated
            Ti, Tb = appB_T(appB_int(p), w)
            # columns: x_in(2), baths (cav loss 2, ancilla 2, F 1), detection vacuum (2)
            Y = sqrt(ηd) * [Ti Tb]
            Y = [Y sqrt(1 - ηd) * I(2)]
            iF = 7
        else
            ηp = p["prop_η"]
            first, second = order == :nmo_oms ? (appB_nmo(p), appB_oms(p)) : (appB_oms(p), appB_nmo(p))
            T1i, T1b = appB_T(first, w)
            T2i, T2b = appB_T(second, w)
            n1, n2 = size(T1b, 2), size(T2b, 2)
            # columns: x_in(2), baths 1 (n1), prop vacuum (2), baths 2 (n2), det vacuum (2)
            out1 = [T1i T1b zeros(2, 2 + n2 + 2)]
            in2 = sqrt(ηp) * out1 + [zeros(2, 2 + n1) sqrt(1 - ηp) * I(2) zeros(2, n2 + 2)]
            out2 = T2i * in2 + [zeros(2, 4 + n1) T2b zeros(2, 2)]
            Y = sqrt(ηd) * out2 + [zeros(2, 4 + n1 + n2) sqrt(1 - ηd) * I(2)]
            iF = order == :nmo_oms ? 4 + n1 + n2 : 2 + n1     # F is the last OMS bath column
        end
        yp = Y[2, :]
        noise = sum(abs2(yp[j]) / 2 for j in eachindex(yp) if j != iF)
        noise / abs2(yp[iF]) + nth
    end
end

relerr(a, b) = maximum(abs.(a .- b) ./ abs.(b))

# ── Verification run ─────────────────────────────────────────────────────────
function run_verification(qoms, Q_no, Q_on)
    # (a) Subsystem drift matrices against Eqs. (B10a), (B11a)
    p = cqnc_params(; γm = 2e-3, κom = 7.0, g = 0.8, κa = 0.3, Δa = -1.2, Δκ = 0.6, gr = 0.15, ηc = 0.8, ηom = 0.7)
    p["oms_Δ"] = 0.3; p["nmo_Δc"] = -0.2
    sub(q, pre) = Dict(replace(k, pre * "_" => "") => v for (k, v) in p if startswith(k, pre * "_"))
    Aoms = numeric_sub(qoms, sub(qoms, "oms"))
    Aoms[4, 4] -= p["oms_γm"]
    Mb, Kinb, _ = appB_oms(p)
    @printf("(a) OMS A vs Eq. (B10a): max |ΔA| = %.1e\n", maximum(abs.(Aoms .- Mb)))
    Anmo = numeric_sub(QuantumStateSpace(nmo_slh()), sub(nothing, "nmo"))
    Mn, _, _ = appB_nmo(p)
    @printf("    NMO A vs Eq. (B11a): max |ΔA| = %.1e\n", maximum(abs.(Anmo .- Mn)))

    # (b) OMS alone against Eq. (13), via SLHQS transfer functions
    ω = 10 .^ range(-2, 2; length = 301)
    po = Dict("oms_ωm" => 1.0, "oms_g" => 0.9, "oms_Δ" => 0.0, "oms_κin" => 10.0, "oms_κloss" => 0.0, "oms_γm" => 1e-3)
    qo = numeric(feedbackreduce(concatenate("x", oms_slh(), loss_slh("det")), "oms_out" => "det_in") |> QuantumStateSpace,
        merge(po, Dict("det_η" => 1.0)))
    Sn = force_noise(qo, ω, 1e-3)
    Sc = S_eq13.(ω; g = 0.9, κom = 10.0, γm = 1e-3)
    @printf("(b) OMS alone vs Eq. (13): max relative error %.1e over ω ∈ [0.01, 100]\n", relerr(Sn, Sc))

    # (c) Lossless cascade with mismatched NMO against Eq. (20), both orders
    pc = table1(; g = 0.7, δ = 0.6, Δκ = 0.6, κa = 0.05, Δa = -1.1)
    Sc = S_eq20.(ω; g = 0.7, ga = sqrt(0.6) * 0.7, κom = 10.0, κc = 6.0, κa = 0.05, Δa = -1.1, γm = 1e-3)
    for (lab, Q) in (("NMO→OMS", Q_no), ("OMS→NMO", Q_on))
        Sn = force_noise(numeric(Q, pc), ω, 1e-3)
        @printf("(c) %s vs Eq. (20) (κa ≠ γm, Δa ≠ −ωm, Ga ≠ Gom): max relative error %.1e\n", lab, relerr(Sn, Sc))
    end

    # (d) The full model with losses, gBS ≠ gDC and thermal noise against the independent
    #     Appendix-B implementation, Table II and a Fig. 5 point
    nth = nth_4K()
    for (lab, Q, order) in (("NMO→OMS", Q_no, :nmo_oms), ("OMS→NMO", Q_on, :oms_nmo))
        for (plab, pp, ωs) in (("Table II", table2(), 10 .^ range(-1, 0; length = 201)),
                               ("Table I, gr = -0.2, g = 3", table1(; g = 3.0, gr = -0.2, ηc = 0.9, ηprop = 0.95), ω))
            Sn = force_noise(numeric(Q, pp), ωs, pp["oms_γm"]; nth)
            Sb = appB_SF(order, pp, ωs; nth)
            @printf("(d) %s, %s: SLHQS vs Appendix B, max relative error %.1e\n", lab, plab, relerr(Sn, Sb))
        end
    end
    Qi = cascade(:integrated)
    pi_ = table2_integrated()
    ωs = 10 .^ range(-1, 0; length = 201)
    @printf("(d) integrated, Table II: SLHQS vs Appendix B, max relative error %.1e\n",
        relerr(force_noise(numeric(Qi, pi_), ωs, pi_["int_γm"]; nth), appB_SF(:integrated, pi_, ωs; nth)))

    # (e) Mechanical damping as a Markov bath port (x and p damped by γm/2) vs the paper's p-only damping
    Qm = cascade(:nmo_oms; markov = true)
    pc = table1(; g = 0.7, κa = 0.05)
    S1 = force_noise(numeric(Q_no, pc), ω, 1e-3)
    S2 = force_noise(numeric(Qm, pc), ω, 1e-3)
    @printf("(e) Markov mechanical port vs p-only damping (no thermal noise), Table I: max relative difference %.1e\n", relerr(S2, S1))
    pt = table2()
    S1 = force_noise(numeric(Q_no, pt), ωs, pt["oms_γm"]; nth)
    S2 = force_noise(numeric(Qm, pt), ωs, pt["oms_γm"]; nth, mechnoise = true)
    @printf("    Table II at 4 K (thermal noise through the port, (nth+½) per quadrature): max relative difference %.1e\n", relerr(S2, S1))

    # (f) Loss formulas (38), (39), (41), (42): optimal S_F / S_SQL at ω = 0.05 ωm, matched NMO
    w = [0.05]
    sq = S_SQL(0.05; γm = 1e-3)
    println("(f) optimal S_F/S_SQL at ω = 0.05 ωm (matched NMO, Table I), model vs closed form:")
    cases = [("ηprop = 0.8", (; ηprop = 0.8), sqrt(0.2), sqrt(0.2) / 0.8),
             ("ηc = 0.9, ηom = 0.8", (; ηc = 0.9, ηom = 0.8),
              sqrt(0.9 + 0.8 - 2 * 0.9 * 0.8) / 0.8, sqrt(0.9 + 0.8 - 2 * 0.9 * 0.8) / (0.8 * abs2(1 - 0.9 * 10 * χcav(0.05, 10.0))))]
    for (lab, kw, c_no, c_on) in cases
        e1 = optimal_envelope(Q_no, g -> table1(; g, kw...), w, 1e-3)
        e2 = optimal_envelope(Q_on, g -> table1(; g, kw...), w, 1e-3)
        @printf("    %-22s NMO→OMS %.4f (Eq. 38/41: %.4f)   OMS→NMO %.4f (Eq. 39/42: %.4f)\n",
            lab, e1.S[1] / sq, c_no, e2.S[1] / sq, c_on)
    end
end

# Substitute into a single subsystem's A by unpromoted names
function numeric_sub(q, pars)
    byname = Dict(string(v) => v for v in parameters(q))
    rules = Dict{Num, Float64}(byname[k] => v for (k, v) in pars if haskey(byname, k))
    return Matrix{Float64}(substitute(q, rules).A)
end

nth_4K() = 1.380649e-23 * 4.0 / (1.054571817e-34 * 2π * 500e3)
