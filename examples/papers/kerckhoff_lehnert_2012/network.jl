# SLH components and the two-TKC coherent-feedback network of Kerckhoff & Lehnert,
# PRL 109, 153602 (2012), supplement Eqs. (6)-(11) and Fig. 7.
using SLHQuantumSystems, SecondQuantizedAlgebra, Symbolics

# TKC, supplement Eq. (6): S = -1, L = -i√(2κ) a, H = Δ a†a + (χ/2) a†² a².
# κ is the paper's *field* decay rate, so SLHQS's L = √κ_E a has κ_E = 2κ.
# kerr = false drops the Kerr term: QuantumStateSpace rejects quartic H even with χ = 0.
function tkc(name; kerr = true)
    subs = [OpticalMode("")]
    a, = operators(subs, "")
    @variables κ Δ χ
    H = Δ * a' * a
    kerr && (H += χ / 2 * a' * a' * a * a)
    return SLH(name, subs, ["in"], ["out"], [-1], [-im * sqrt(2κ) * a], H)
end

# The linearisation of a TKC about a mean field ā (fixed point). Shifting a → ā + a in
# (χ/2)a†²a² leaves, at second order, 2χ|ā|² a†a + (χ/2)(ā² a†² + ā*² a²).
# ār, āi are the real and imaginary parts of ā (real symbols).
function tkc_linearized(name)
    subs = [OpticalMode("")]
    a, = operators(subs, "")
    @variables κ Δ χ ar ai
    n̄ = ar^2 + ai^2
    ā2 = (ar^2 - ai^2) + 2im * ar * ai           # ā²
    H = (Δ + 2χ * n̄) * a' * a + χ / 2 * (ā2 * a' * a' + conj(ā2) * a * a)
    return SLH(name, subs, ["in"], ["out"], [-1], [-im * sqrt(2κ) * a], H)
end

# Beamsplitter, supplement Eq. (7): S = [μ -ν*; ν μ].
function bs(name, μ, ν)
    return SLH(name, Subspace[], ["in1", "in2"], ["out1", "out2"], [μ -conj(ν); ν μ], [0, 0], 0)
end

# Lossy line, a beamsplitter with power transmission η mixing in vacuum at in2.
function loss(name; η = nothing)
    isnothing(η) && (@variables η)
    return bs(name, sqrt(η), sqrt(1 - η))
end

# Phase shifter, supplement Eq. (8): S = e^{iφ}.
# φ = nothing gives a symbolic phase φ; a number gives a numeric S.
function phaseshift(name; φ = nothing)
    if isnothing(φ)
        @variables φ
        return SLH(name, Subspace[], ["in"], ["out"], [cos(φ) + im * sin(φ)], [0], 0)
    end
    return SLH(name, Subspace[], ["in"], ["out"], [cis(φ)], [0], 0)
end

# Coherent drive, supplement Eq. (9): S = 1, L = α. α = αr + iαi with real symbols, so
# that conj(α) is explicit in everything built from it.
function drive(name)
    @variables αr αi
    return SLH(name, Subspace[], ["in"], ["out"], [1], [αr + im * αi], 0)
end

# The quadrature hybrid as two beamsplitters, μ = 1/√2, ν = i/√2 (supplement, after Eq. 11).
#   BA: in1 = In1 drive, in2 = return from TKC0;  out1 → TKC1, out2 = Out1
#   BB: in1 = In0 drive, in2 = return from TKC1;  out1 → TKC0, out2 = Out0
# The TKC branches are hybrid → loss → TKC → phase → hybrid (one lumped "round trip"
# loss and phase per interconnection, as in Fig. 7).
const μH = 1 / sqrt(2)
const νH = im / sqrt(2)

"""
    multivibrator(; kerr = true, drives = true, lossy = true, linearized = false)

The Fig. 7 network as one SLH. With `drives`, the coherent drives W0, W1 are fed into In0,
In1 (supplement Eq. 11) and the network inputs are the vacuum inputs of W0, W1. With
`linearized`, the TKCs are replaced by their linearisation about a mean field.
"""
function multivibrator(; kerr = true, drives = true, lossy = true, linearized = false,
        φ = nothing, η = nothing, lossafter = false, verbose = false)
    mk(name) = linearized ? tkc_linearized(name) : tkc(name; kerr)
    parts = SLH[bs("BA", μH, νH), bs("BB", μH, νH), mk("TKC0"), mk("TKC1"),
        phaseshift("P0"; φ), phaseshift("P1"; φ)]
    lossy && append!(parts, [loss("L0"; η), loss("L1"; η)])
    drives && append!(parts, [drive("W0"), drive("W1")])
    net = concatenate("net", parts...)
    conns = Pair{String, String}[]
    # each branch: hybrid → [loss] → TKC → phase → [loss] → hybrid
    for (k, hout, hin) in (("0", "BB_out1", "BA_in2"), ("1", "BA_out1", "BB_in2"))
        T, P, Lo = "TKC" * k, "P" * k, "L" * k
        if lossy && !lossafter
            append!(conns, [hout => Lo * "_in1", Lo * "_out1" => T * "_in", T * "_out" => P * "_in", P * "_out" => hin])
        elseif lossy
            append!(conns, [hout => T * "_in", T * "_out" => P * "_in", P * "_out" => Lo * "_in1", Lo * "_out1" => hin])
        else
            append!(conns, [hout => T * "_in", T * "_out" => P * "_in", P * "_out" => hin])
        end
    end
    drives && append!(conns, ["W0_out" => "BB_in1", "W1_out" => "BA_in1"])
    verbose || return feedbackreduce(net, conns...)
    for c in conns
        t = @elapsed net = feedbackreduce(net, c)
        println("  feedbackreduce ", c, ": ", round(t, digits = 2), " s"); flush(stdout)
    end
    return net
end

# Parameter of a network by its promoted name, e.g. param(net, "net_TKC0_κ")
param(sys, name) = only(filter(p -> string(p) == name, parameters(sys)))
