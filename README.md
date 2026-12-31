# PoincareInvariants.jl

*Julia library for the computation of Poincaré integral invariants.*

[![Docs (stable)](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliagni.github.io/PoincareInvariants.jl/stable/)
[![Docs (dev)](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliagni.github.io/PoincareInvariants.jl/dev/)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![PkgEval Status](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/P/PoincareInvariants.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/P/PoincareInvariants.html)
[![CI](https://github.com/JuliaGNI/PoincareInvariants.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/PoincareInvariants.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Codecov](https://codecov.io/gh/JuliaGNI/PoincareInvariants.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/PoincareInvariants.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.3661225.svg)](https://doi.org/10.5281/zenodo.3661225)

PoincareInvariants.jl computes the first (line-integral, $I_1 = \oint_{\gamma} \vartheta_i(q)\,dq^i$) and second (surface-integral, $I_2 = \int_S \omega_{ij}(q)\,dq^i\,dq^j$) Poincaré integral invariants of Hamiltonian and Lagrangian dynamical systems.
These invariants provide diagnostics for analysing the long-time accuracy of numerical integrators and distinguishing symplectic from non-symplectic methods.

## Installation

PoincareInvariants.jl requires Julia 1.12 or later. Install it with the Julia package manager:

```julia
using Pkg
Pkg.add("PoincareInvariants")
```

To enable the optional Makie plotting helpers (`PoincareInvariantsMakieExt`), install and load a Makie backend such as `CairoMakie`.

## Features

- **First Poincaré invariant**: `FirstPoincareInvariant` (alias `FirstPI`) and `CanonicalFirstPI`, with a spectral Fourier/trapezoidal plan (`FirstFourierPlan`, default) and a finite-difference plan (`FirstFinDiffPlan`).
- **Second Poincaré invariant**: `SecondPoincareInvariant` (alias `SecondPI`) and `CanonicalSecondPI`, with a 2D Chebyshev spectral Padua-point plan (`SecondChebyshevPlan`, default) and a finite-difference plan (`SecondFinDiffPlan`, supporting square `N` and non-square `(Nx, Ny)` grids).
- **Canonical and custom differential forms**: built-in `canonical_one_form!` and `CanonicalSymplecticMatrix`, plus support for arbitrary in-place one- and two-forms `form(out, t, z, p)` matching `GeometricEquations.jl` and `GeometricProblems.jl` conventions.
- **Unified setup and evaluation interface**: `AbstractPoincareInvariant`, `compute!`, `getpoints`, `getpointspec`, `getpointnum`, `getdim`, `getform`, and `getplan`. `compute!` accepts point matrices, trajectory vectors, or `GeometricSolutions.EnsembleSolution` objects.
- **JuliaGNI ecosystem integration**: `PIEnsembleProblem` builds a `GeometricEquations.EnsembleProblem` directly from `ODE`, `HODE`, `PODE`, `IODE`, and `LODE` problems for integration with `GeometricIntegrators.jl`.
- **Optional Makie plotting extension**: loading a Makie backend activates `plot_invariant`, `plot_invariant!`, `plot_loop`, `plot_loop!`, `plot_surface`, and `plot_surface!`.

## Quick Start

Evaluate the canonical first Poincaré invariant on a circle of radius $r$ in 2D phase space:

```julia
using PoincareInvariants

r = 0.5
pinv = CanonicalFirstPI{Float64, 2}(500)
pts = getpoints(ϕ -> (r * sinpi(2ϕ), r * cospi(2ϕ)), pinv)
I1 = compute!(pinv, pts)  # ≈ π * r^2
```

Track conservation along a numerical trajectory with `GeometricIntegrators.jl` and `GeometricProblems.jl`, and plot the relative error with `CairoMakie`. Install the example dependencies first:

```julia
using Pkg
Pkg.add(["GeometricIntegrators", "GeometricProblems", "CairoMakie"])
```

```julia
using PoincareInvariants
using GeometricIntegrators
using GeometricProblems.HarmonicOscillator
using CairoMakie

prob = hodeproblem([0.0], [0.0]; timespan = (0.0, 5.0), timestep = 0.2)

r = 0.5
pinv = CanonicalFirstPI{Float64, 2}(500)
ens = PIEnsembleProblem(prob, pinv, ϕ -> (r * sinpi(2ϕ), r * cospi(2ϕ)))

sol = integrate(ens, PartitionedGauss(1))
Is = compute!(pinv, sol)

fig = plot_invariant(pinv, sol; title = "PartitionedGauss")
```

For noncanonical systems, pass an in-place one- or two-form `form(out, t, z, p)` to `FirstPI` or `SecondPI` and pass any parameters `p` to `compute!(pinv, sol, p)`.

## Documentation and Citation

Full documentation is hosted online in [stable](https://juliagni.github.io/PoincareInvariants.jl/stable/) and [development](https://juliagni.github.io/PoincareInvariants.jl/dev/) versions. It covers:

- **Tutorial**: end-to-end canonical and noncanonical workflows with `PIEnsembleProblem`.
- **Theory**: mathematical definitions of the first and second Poincaré integral invariants.
- **Implementation**: spectral Fourier and Chebyshev/Padua plans and finite-difference alternatives.
- **Convergence**: accuracy of the spectral plans with increasing sample counts under loop and surface deformation.
- **Examples**: harmonic oscillator, pendulum, massless charged particle, and Lotka-Volterra systems.
- **Reference**: complete API documentation.

To cite this package, refer to the Zenodo archive at [doi:10.5281/zenodo.3661225](https://doi.org/10.5281/zenodo.3661225).

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git
hooks.
