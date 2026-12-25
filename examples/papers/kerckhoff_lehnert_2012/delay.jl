# The nonlinear network with propagation delays, written by hand: neither SLHQuantumSystems
# (zero-delay SLH) nor Breadboard (linear scattering) can represent it.
#
#   a_k' = -(iΔ + κ) a_k - iχ|a_k|² a_k + i√(2κ) d_k          (TKC, supplement Eq. 6)
#   r_k  = -d_k - i√(2κ) a_k                                   (TKC output)
#   d0(t) = (α0 + i g r1(t - τ))/√2,  d1(t) = (α1 + i g r0(t - τ))/√2,   g = √η e^{iφ}
#   Out0(t) = (iα0 + g r1(t - τ))/√2,  Out1(t) = (iα1 + g r0(t - τ))/√2   (up to a constant delay)
#
# τ is the TKC-to-TKC delay (one cable round trip). With τ → 0 this is the SLH network
# (hybrid μ = 1/√2, ν = i/√2; branch TKC → phase → loss → hybrid), solved here by fixed-step
# RK4 with linear interpolation of the delayed outputs. τ = 0 is handled by solving the
# algebraic loop d = (α + i g r_other)/√2 exactly.

function delay_run(; κ, Δ, χ, φ, η, τ, α, T, h = 0.01, z0 = zeros(ComplexF64, 2), tsave = 0.0)
    g = sqrt(η) * cis(φ)
    c = sqrt(2κ)
    N = round(Int, T / h)
    lag = τ / h
    rhist = zeros(ComplexF64, 2, N + 1)    # r_k at the grid points
    z = copy(z0)
    function drives(t, z, rdel)
        if τ == 0
            # d0 = (α0 + i g (-d1 - i c a1))/√2, d1 = (α1 + i g (-d0 - i c a0))/√2
            s = 1 / sqrt(2)
            b0 = s * (α[1] + g * c * z[2]); b1 = s * (α[2] + g * c * z[1])
            k = -im * g * s
            d0 = (b0 + k * b1) / (1 - k^2); d1 = (b1 + k * b0) / (1 - k^2)
            return d0, d1
        end
        return (α[1] + im * g * rdel[2]) / sqrt(2), (α[2] + im * g * rdel[1]) / sqrt(2)
    end
    function delayed(t)                     # r(t - τ), zero before t = τ (network starts empty)
        x = (t - τ) / h
        x < 0 && return (0.0im, 0.0im)
        i = floor(Int, x); f = x - i
        i + 2 > size(rhist, 2) && (f = 0.0)
        r0 = (1 - f) * rhist[1, i + 1] + f * rhist[1, min(i + 2, end)]
        r1 = (1 - f) * rhist[2, i + 1] + f * rhist[2, min(i + 2, end)]
        return (r0, r1)
    end
    function deriv(t, z)
        d0, d1 = drives(t, z, delayed(t))
        return [-(im * Δ + κ) * z[1] - im * χ * abs2(z[1]) * z[1] + im * c * d0,
                -(im * Δ + κ) * z[2] - im * χ * abs2(z[2]) * z[2] + im * c * d1]
    end
    function outputs(t, z)
        d0, d1 = drives(t, z, delayed(t))
        r = (-d0 - im * c * z[1], -d1 - im * c * z[2])
        return r
    end
    nsave = count(i -> i * h >= tsave, 0:N)
    ts = Float64[]; P0 = Float64[]; P1 = Float64[]
    sizehint!(ts, nsave); sizehint!(P0, nsave); sizehint!(P1, nsave)
    for i in 0:N
        t = i * h
        r = outputs(t, z)
        rhist[1, i + 1], rhist[2, i + 1] = r
        if t >= tsave
            rd = τ == 0 ? r : delayed(t)
            push!(ts, t)
            push!(P0, abs2((im * α[1] + g * rd[2]) / sqrt(2)))
            push!(P1, abs2((im * α[2] + g * rd[1]) / sqrt(2)))
        end
        i == N && break
        k1 = deriv(t, z)
        k2 = deriv(t + h / 2, z + h / 2 * k1)
        k3 = deriv(t + h / 2, z + h / 2 * k2)
        k4 = deriv(t + h, z + h * k3)
        z = z + h / 6 * (k1 + 2k2 + 2k3 + k4)
    end
    return ts, P0, P1, z
end
