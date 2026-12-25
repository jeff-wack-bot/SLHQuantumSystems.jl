# Breadboard ScatteringSystem → Potapov stages → SLHQuantumSystems SLH.
#
# Two constructions of the same SLH:
#   potapov_slh_network: one SLH per stage, then SLHQS `concatenate` + `feedbackreduce`
#                        (2 connections per stage boundary for a 2-port network).
#   potapov_slh_series:  the series product written out (Gough–James), giving S, L, H
#                        directly; SLHQS has no series-product function.
# `delay_to_slh` is the one-call bridge prototype.

using SLHQuantumSystems, SecondQuantizedAlgebra

# SLHQS names may not contain '_'; Breadboard port names can (e.g. "ITM_b")
portname(s) = replace(string(s), "_" => "")

function mode_slh(name, p, v, ins, outs)
    subs = [OpticalMode("")]
    a, = operators(subs, "")
    κ, Δ = -2real(p), -imag(p)
    N = length(v)
    S = Matrix{Int}(I, N, N)
    return SLH(name, subs, ins, outs, S, [sqrt(κ) * v[i] * a for i in 1:N], Δ * a' * a)
end

unitary_slh(name, U, ins, outs) = SLH(name, Subspace[], ins, outs, U, zeros(Int, size(U, 1)), 0)

stage_names(stages) = [st[1] === :mode ? "m$(findfirst(==(st), filter(s -> s[1] === :mode, stages)))" : "U" for st in stages]

"""
    potapov_slh_network(name, stages, ins, outs) → SLH

Concatenate one SLH per stage and connect stage k's outputs to stage k+1's inputs.
The ports of the result keep their stage prefix ("m1_in1", "U_out1"); they are renamed
to `ins`, `outs` by rebuilding the SLH (SLHQS has no port-renaming function).
"""
function potapov_slh_network(name, stages, ins, outs)
    names = stage_names(stages)
    syss = [st[1] === :mode ? mode_slh(nm, st[2], st[3], ins, outs) : unitary_slh(nm, st[2], ins, outs)
            for (st, nm) in zip(stages, names)]
    net = concatenate(name, syss...)
    conns = Pair[]
    for k in 1:(length(syss) - 1), j in eachindex(ins)
        push!(conns, "$(names[k])_$(outs[j])" => "$(names[k + 1])_$(ins[j])")
    end
    net = feedbackreduce(net, conns...)
    # rename the remaining ports by rebuilding (promoted = true skips the '_' check)
    perm_in = [findfirst(==("$(names[1])_$i"), net.inputs) for i in ins]
    perm_out = [findfirst(==("$(names[end])_$o"), net.outputs) for o in outs]
    return SLH(name, net.subspaces, ins, outs, net.S[perm_out, perm_in], net.L[perm_out], net.H; promoted = true)
end

"""
    potapov_slh_series(name, stages, ins, outs) → SLH

The series product G_K ◁ ⋯ ◁ G_1 of the stages (G_1 acts first):

    G2 ◁ G1 = (S2 S1,  S2 L1 + L2,  H1 + H2 + (L2† S2 L1 - L1† S2† L2)/2i)

with one Fock mode per Potapov stage.
"""
function potapov_slh_series(name, stages, ins, outs)
    M = nmodes(stages)
    subs = [OpticalMode("m$k") for k in 1:M]
    ops = [only(operators(subs, "m$k")) for k in 1:M]
    N = length(ins)
    S = Matrix{ComplexF64}(I, N, N)
    L = Any[0 for _ in 1:N]
    H = 0
    k = 0
    for st in stages
        if st[1] === :unitary
            S2 = st[2]
            L2 = Any[0 for _ in 1:N]
            H2 = 0
        else
            k += 1
            p, v = st[2], st[3]
            κ, Δ = -2real(p), -imag(p)
            S2 = Matrix{ComplexF64}(I, N, N)
            L2 = Any[sqrt(κ) * v[i] * ops[k] for i in 1:N]
            H2 = Δ * ops[k]' * ops[k]
        end
        S2L1 = [sum(S2[i, j] * L[j] for j in 1:N) for i in 1:N]
        cross = sum(adjoint(L2[i]) * S2L1[i] - adjoint(S2L1[i]) * L2[i] for i in 1:N) / (2im)
        H = H + H2 + cross
        L = [S2L1[i] + L2[i] for i in 1:N]
        S = S2 * S
    end
    return SLH(name, subs, ins, outs, S, simplify.(L), simplify(H))
end

"""
    delay_to_slh(sys::ScatteringSystem; T0, ωmax, σmin = -Inf, side = :input, name = "delaynet")
        → (slh, stages, poles)

Bridge prototype: find the poles of a Breadboard delay network with |Im p| ≤ ωmax and
Re p ≥ σmin, extract one Potapov factor per pole, and return the SLH with one Fock mode
per trapped mode. Port names are the Breadboard `u` names (inputs) and `y` names
(outputs), with '_' removed.
"""
function delay_to_slh(sys; T0, ωmax, σmin = -Inf, side = :input, name = "delaynet", series = true)
    d = netdata(sys)
    poles = filter(p -> real(p) >= σmin, find_poles(d; T0, ωmax))
    stages = potapov_stages(d, poles; side)
    ins, outs = portname.(sys.u), portname.(sys.y)
    slh = series ? potapov_slh_series(name, stages, ins, outs) : potapov_slh_network(name, stages, ins, outs)
    return slh, stages, poles
end

# The 2×2 annihilation-basis transfer matrix out of an SLHQS transfer function
function tf_matrix(T, ins, outs, k)
    return [T["$(o)_a", "$(i)_a"][k] for o in outs, i in ins]
end
