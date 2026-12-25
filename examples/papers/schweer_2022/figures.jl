# Figures 2, 3, 5 and 6 of the paper. Figs. 2, 3 and 5 show S_F at the optimal measurement strength
# for each frequency (minimum over g; Eqs. 30, 35, 36); Fig. 6 uses the fixed Table II values.

const ωstar = sqrt((0.9 - 0.81) / (1 - 0.9)) * 10 / 2      # Eq. (33) for δ = 1, Δ = 0.9, κom = 10
const ωgrid = sort(unique(vcat(10 .^ range(-2, 2; length = 500), 1 .+ range(-0.03, 0.03; length = 121),
    ωstar .+ range(-0.05, 0.05; length = 41))))

function bounds!(ax, ω; γm = 1e-3, ylo = 1e-2, yhi = 1e8)
    sql = S_SQL.(ω; γm); cq = S_CQNC.(ω; γm)
    band!(ax, ω, sql, fill(yhi, length(ω)); color = (:gray, 0.25))
    band!(ax, ω, fill(ylo, length(ω)), cq; color = (:gray, 0.25))
    lines!(ax, ω, sql; color = :gray40, linewidth = 1, label = "SQL, Eq. (15)")
    lines!(ax, ω, cq; color = :gray40, linewidth = 1, linestyle = :dot, label = "CQNC limit, Eq. (26)")
end

function logaxis(pos; title = "", xlabel = "ω (units of ωm)")
    ax = Axis(pos; xscale = log10, yscale = log10, xlabel, ylabel = "S_F (units of ħ m γm ωm)", title,
        xticks = LogTicks(-2:2), yticks = LogTicks(0:3:6))
    xlims!(ax, 1e-2, 1e2); ylims!(ax, 1e-1, 1e7)
    return ax
end

report(lab, e) = @printf("  %-40s g_opt ∈ [%.2g, %.2g], %d unstable g, %d frequencies at a grid edge\n",
    lab, minimum(e.g), maximum(e.g), e.nunstable, e.edge)

function make_figures(Q_no, Q_on)
    ω = ωgrid
    off = findall(w -> w ≤ 0.1, ω)       # "off resonance", below
    hi = findall(w -> w ≥ 30, ω)
    sql = S_SQL.(ω; γm = 1e-3)

    # ── Fig. 2: ancilla linewidth mismatch ──────────────────────────────────
    t = time()
    println("Fig. 2: κa ≠ γm (order-independent; NMO→OMS shown)")
    fig = Figure(size = (650, 450))
    ax = logaxis(fig[1, 1]; title = "Fig. 2: ancilla linewidth κa ≠ γm (Table I)")
    bounds!(ax, ω)
    for (κa, col, ls) in ((0.1, :seagreen, :solid), (10.0, :firebrick, :dash))
        e = optimal_envelope(Q_no, g -> table1(; g, κa), ω, 1e-3)
        report("κa = $κa ωm", e)
        lines!(ax, ω, e.S; color = col, linestyle = ls, linewidth = 2, label = "κa = $κa ωm")
        r = e.S[off] ./ sql[off]
        κa < 1 && @printf("    S_F/S_SQL for ω ≤ 0.1: %.3f – %.3f (Eq. 31: κa/2ωm = %.3f)\n", minimum(r), maximum(r), κa / 2)
        @printf("    S_F/S_SQL at ω = 0.01: %.3f; at ω = 100: %.3f\n", e.S[1] / sql[1], e.S[end] / sql[end])
        # the Eq. (29) closed form, minimised over G
        Sc = map(ω) do w
            cm, ca = χm(w; γm = 1e-3), χa(w; Δa = -1.0, κa)
            abs(cm + ca) / (1e-3 * abs2(cm)) + κa * abs2(ca) / (2e-3 * abs2(cm)) * ((w^2 + κa^2 / 4) + 1)
        end
        @printf("    vs Eq. (29) minimised over G: max relative error %.1e\n", relerr(e.S, Sc))
    end
    axislegend(ax; position = :lt, framevisible = false, labelsize = 11)
    save(joinpath(FIGDIR, "fig2_kappa_a_mismatch.png"), fig)
    @printf("  %.0f s\n", time() - t)

    # ── Fig. 3: measurement-strength mismatch ───────────────────────────────
    t = time()
    println("Fig. 3: Γa ≠ Γom")
    fig = Figure(size = (650, 450))
    ax = logaxis(fig[1, 1]; title = "Fig. 3: measurement-strength mismatch (Table I)")
    bounds!(ax, ω)
    cases = (("Γa = Γom: δ = Δ = 0.9", (; δ = 0.9, Δκ = 0.9), :seagreen, :solid),
             ("ga = √δ g, δ = 0.9, κc = κom", (; δ = 0.9), :firebrick, :dash),
             ("g = ga, κc = Δ κom, Δ = 0.9", (; Δκ = 0.9), :purple, :dashdot))
    for (lab, kw, col, ls) in cases
        e = optimal_envelope(Q_no, g -> table1(; g, kw...), ω, 1e-3)
        report(lab, e)
        δ = get(kw, :δ, 1.0); Δ = get(kw, :Δκ, 1.0)
        @printf("    S_F/S_SQL at ω = 0.01: %.4f (Eq. 35: |1-δ/Δ| = %.4f + CQNC term)\n", e.S[1] / sql[1], abs(1 - δ / Δ))
        @printf("    S_F/S_SQL at ω = 100:  %.4f (Eq. 36: |1-δΔ| = %.4f)\n", e.S[end] / sql[end], abs(1 - δ * Δ))
        if δ == 1.0
            ωs = sqrt((δ * Δ - Δ^2) / (1 - δ * Δ)) * 10 / 2
            far = findall(w -> w > 2, ω)
            k = far[argmin(e.S[far] ./ S_CQNC.(ω[far]; γm = 1e-3))]
            ks = argmin(abs.(ω .- ωs))
            @printf("    ω* (Eq. 33) = %.4f ωm; S_F/S_CQNC at ω*: %.4f; minimum of S_F/S_CQNC for ω > 2 at ω = %.4f\n",
                ωs, e.S[ks] / S_CQNC(ω[ks]; γm = 1e-3), ω[k])
            vlines!(ax, [ωs]; color = :black, linewidth = 0.8, linestyle = :dot)
            text!(ax, ωs, 3e6; text = "ω*", align = (:center, :bottom), fontsize = 12)
        end
        lines!(ax, ω, e.S; color = col, linestyle = ls, linewidth = 2,
            label = lab)
    end
    axislegend(ax; position = :lt, framevisible = false, labelsize = 11)
    save(joinpath(FIGDIR, "fig3_measurement_strength_mismatch.png"), fig)
    @printf("  %.0f s\n", time() - t)

    # ── Fig. 5: beam-splitter vs down-conversion mismatch, both orders ──────
    t = time()
    println("Fig. 5: gr = (gBS − gDC)/(gBS + gDC) ≠ 0, both orders")
    fig = Figure(size = (650, 750))
    for (row, gr) in enumerate((0.2, -0.2))
        ax = logaxis(fig[row, 1]; title = "Fig. 5($(row == 1 ? 'a' : 'b')): gr = $gr (Table I)",
            xlabel = row == 2 ? "ω (units of ωm)" : "")
        bounds!(ax, ω)
        pick = [1, off[end], findfirst(≥(10), ω), length(ω)]
        for (lab, Q, col, ls) in (("NMO → OMS", Q_no, :royalblue, :dash), ("OMS → NMO", Q_on, :darkorange, :dashdot))
            # formal minimum over all g (the paper's curves, as far as the text says), and over stable g only
            e = optimal_envelope(Q, g -> table1(; g, gr), ω, 1e-3; stable_only = false)
            es = optimal_envelope(Q, g -> table1(; g, gr), ω, 1e-3; stable_only = true)
            report("gr = $gr, $lab, all g", e)
            unst = [!isstable(numeric(Q, table1(; g, gr))) for g in e.g]
            @printf("    optimal g is dynamically unstable at %d of %d frequencies\n", count(unst), length(ω))
            @printf("    S_F/S_SQL: ω = 0.01 %.3f, ω = 0.1 %.3f, ω = 10 %.3f, ω = 100 %.3f\n", (e.S[pick] ./ sql[pick])...)
            lines!(ax, ω, e.S; color = col, linestyle = ls, linewidth = 2, label = lab)
            if any(unst)
                report("gr = $gr, $lab, stable g only", es)
                @printf("    stable only, S_F/S_SQL: ω = 0.01 %.3f, ω = 0.1 %.3f, ω = 10 %.3f, ω = 100 %.3f\n", (es.S[pick] ./ sql[pick])...)
                lines!(ax, ω, es.S; color = (col, 0.6), linestyle = :dot, linewidth = 1.5, label = "$lab, stable g only")
            end
        end
        if gr < 0
            gth = sqrt(1e-3 * 10.0 / (4 * abs(gr)))
            gs = 10 .^ range(-2, 0; length = 2001)
            gnum = gs[findfirst(g -> !isstable(numeric(Q_no, table1(; g, gr))), gs)]
            @printf("  gr = %.1f: NMO unstable for g > %.4f (eigenvalues of A); adiabatic estimate √(κa κc /4|gr|) = %.4f\n", gr, gnum, gth)
        end
        axislegend(ax; position = :lt, framevisible = false, labelsize = 11)
    end
    save(joinpath(FIGDIR, "fig5_gBS_gDC_mismatch.png"), fig)
    @printf("  %.0f s\n", time() - t)

    # ── Fig. 6: Table II, losses, T = 4 K ───────────────────────────────────
    t = time()
    println("Fig. 6: Table II, T = 4 K, nth = $(round(nth_4K(), sigdigits = 4))")
    ω6 = 10 .^ range(-1, 0; length = 600)
    nth = nth_4K()
    p2 = table2()
    Qm = 1 / p2["oms_γm"]
    fig = Figure(size = (650, 450))
    ax = Axis(fig[1, 1]; xscale = log10, xlabel = "ω (units of ωm)", ylabel = "S_F (units of ħ m γm ωm) / Qm",
        title = "Fig. 6: Table II, T = 4 K", xticks = ([0.1, 0.2, 0.5, 1], ["0.1", "0.2", "0.5", "1"]))
    xlims!(ax, 0.1, 1); ylims!(ax, 0.45, 1.5)
    sql6 = S_SQL.(ω6; γm = p2["oms_γm"]) ./ Qm
    band!(ax, ω6, sql6, fill(2.0, length(ω6)); color = (:gray, 0.25))
    lines!(ax, ω6, sql6; color = :gray40, linewidth = 1, label = "SQL")
    Qi = cascade(:integrated)
    pint = table2_integrated()
    curves = (("integrated setup", numeric(Qi, pint), :seagreen, :solid),
              ("NMO → OMS", numeric(Q_no, p2), :royalblue, :dash),
              ("OMS → NMO", numeric(Q_on, p2), :darkorange, :dashdot))
    for (lab, Qn, col, ls) in curves
        S = force_noise(Qn, ω6, p2["oms_γm"]; nth) ./ Qm
        r = S ./ sql6
        @printf("  %-18s S_F/Qm at ω = 0.1: %.3f;  S_F/S_SQL at ω = 0.1: %.3f, min over [0.1, 0.5]: %.3f\n",
            lab, S[1], r[1], minimum(r[ω6 .≤ 0.5]))
        lines!(ax, ω6, S; color = col, linestyle = ls, linewidth = 2, label = lab)
    end
    axislegend(ax; position = :lb, framevisible = false, labelsize = 11)
    save(joinpath(FIGDIR, "fig6_table2_4K.png"), fig)
    @printf("  %.0f s\n", time() - t)
end
