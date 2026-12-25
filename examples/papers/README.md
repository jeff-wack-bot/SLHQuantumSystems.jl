# Paper models

Models of seven published quantum-optics and optomechanics papers, built with SLHQuantumSystems
(SLH triples, `concatenate`, `feedbackreduce`, linear state space) and Breadboard.jl (linear
scattering networks with propagation delays). Each model gives the system Hamiltonian, the
input–output relations, and reproductions of the paper's theory figures. Each one is checked against
the paper's closed forms or an independent calculation.

Each `<paper>/README.md` describes the system, the I/O relations, every figure's agreement, the
verification residuals, and notes on where the packages needed workarounds.

| paper | system | figures |
|---|---|---|
| `buonanno_chen_2002` | signal-recycled interferometer as an optical spring | 5, 7, 8, 10 |
| `mcculler_2021` | LIGO quantum noise with squeezed injection, losses, mismatch | 2 (part), 3, 4 |
| `schweer_2022` | cascaded optomechanical system and negative-mass oscillator | 2, 3, 5, 6 |
| `dania_2025` | coherent-scattering cooling of a levitated nanoparticle | 2, 3 (theory curves) |
| `du_2025` | Fano-mirror optomechanics with coherent feedback loops | 3, 5, 6, 7, 9, 10 |
| `tabak_mabuchi_2016` | trapped modes in linear networks with delays (Potapov factors → SLH) | 3, 6, 8, 10, 12, 14 |
| `kerckhoff_lehnert_2012` | Kerr-cavity coherent feedback multivibrator (nonlinear, mean field) | 2, 3, 4, 5c, S8c, S10 |

Only theory curves are reproduced; experimental data are not included.

## Running

This folder is its own environment. It uses this package from `../..` and Breadboard from a
checkout next to this repository (`../../../Breadboard`, set in `Project.toml` under `[sources]`).
From the repository root:

    julia --project=examples/papers -e 'using Pkg; Pkg.instantiate()'
    julia --project=examples/papers examples/papers/<paper>/model.jl

Each model takes 2–5 minutes, mostly symbolic state-space construction, and writes its figures to
`<paper>/figures/`.
