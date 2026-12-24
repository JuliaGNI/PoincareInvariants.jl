# Changelog

All notable changes to `PoincareInvariants.jl` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
project follows [Semantic Versioning](https://semver.org/) — with the usual 0.x convention that
a **minor** version bump may contain breaking changes.

## [Unreleased] — targeting 0.5.4

### Changed

- Added `test/quality/explicit_imports.jl` in `core` to run `ExplicitImports.test_explicit_imports` on `PoincareInvariants` and `PoincareInvariantsMakieExt`, with `ExplicitImports` added to `test/Project.toml`, and removed the unused `GeometricSolution` and `@argcheck` imports from `src/PoincareInvariants.jl` and `src/SecondChebyshevPlans.jl`.
- Compat: `GeometricSolutions` from `"0.6.6, 0.7"` to `"0.6.6, 0.7, 0.8"`. The breaking change of
  GeometricSolutions 0.8, the removal of the type parameter `N` of `TimeSeries`, does not reach the
  package: it names no `TimeSeries` type and reads the number of steps through `ntime`. No result
  changes. The test environment still resolves GeometricSolutions 0.7, because no release of
  GeometricIntegrators or GeometricProblems that it allows accepts 0.8.

### Fixed

- The circular-path comment in `test/FirstFourierPlans.jl` now states
  `ḟ⋅θ = 2π * R^2 (constant in ϕ), so ∫ ḟ⋅θ dϕ = 2π * R^2 is exact`, matching `I = 2π * R^2`
  rather than `2π * R` (which omits a factor of `R`). Nothing in `src/` or in the test code or
  assertions changes, so a reader of the test no longer sees a comment that contradicts the tested
  value. `scripts/verify_first_fourier_integral.jl` holds the analytic and numerical verification
  of this integral, including failing controls for `2π * R` and for an exact one-form.

## [0.5.3] — 2026-11-15

### Changed

- The `[compat]` floors are raised so that the CI Downgrade job, which resolves `Project.toml`
  and `test/Project.toml` together at their lower bounds on Julia 1.12, can install them:
  - `FFTW = "1.3.1"`, from 1. FFTW 1.3.1 is the first release that allows AbstractFFTs 1, which
    ContinuumArrays (through GeometricIntegrators) and FFTA (through Makie) require.
  - `StaticArrays = "1.9.13"`, from 1. GeometricIntegrators 0.18.6 requires SimpleSolvers
    0.14.1 or later in 0.14, and each of these releases requires StaticArrays 1.9.13.
  - In `test/Project.toml`, the `GeometricIntegrators` floor is 0.18.6, from 0.18.5: the joint
    resolve cannot install the old floor.
- `test/Project.toml` has `[compat]` entries for its test-only dependencies Aqua, CairoMakie,
  Documenter, DoubleFloats and SafeTestsets. Without an entry, the Downgrade job installs the
  oldest release of each. `Aqua = "0.8.14"` because Aqua 0.8.14 is the first release whose piracy
  check runs on Julia 1.12; 0.8.13 and older read the field `TypeName.mt`, which Julia 1.12 does
  not have. `DoubleFloats = "1.2.5"` is the oldest release that the joint resolve can install.
- `deploydocs` names `devbranch = "main"`. Without it, Documenter reads the default branch with
  `git remote show origin`. That call fails in a private repository whose checkout keeps no
  token, and Documenter then falls back to `master`: a push to `main` deploys no development
  docs, with the job green.
- Compat: `GeometricSolutions` from `"0.6.6"` to `"0.6.6, 0.7"`. The breaking change of
  GeometricSolutions 0.7, a fifth type parameter of `EnsembleSolution`, does not reach the
  package: it names `EnsembleSolution` only without parameters, in method signatures.
- Compat: in `test/Project.toml`, `GeometricProblems` from `"0.9.0"` to `"0.10"`. The tests do
  not use `LinearWave`, the one breaking change of GeometricProblems 0.10.
- Compat: in `test/Project.toml`, `GeometricIntegrators` admits 0.19 (`"0.18.6, 0.19"`). Only
  GeometricIntegrators 0.19.1 and later accept GeometricSolutions 0.7. The tests use no
  symplectic Euler method, whose letters GeometricIntegrators 0.19 exchanges.

## [0.5.2] — 2026-10-24

### Changed

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  The Aqua check in `test/quality/aqua.jl` no longer overrides `tmax` of its persistent-tasks
  test: on Julia 1.12 the check takes 2.8 s, where the override of 300 s existed for a check that
  also built `PoincareInvariantsMakieExt` and took 58 s and 97 s on Julia 1.11.
- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.
- `Pkg.test()` no longer runs the doctests. `test/quality/doctests.jl` is now the group
  `doctests`, which an empty `ARGS` does not run; `Pkg.test(test_args = ["doctests"])` runs it. In
  CI the Doctests job stays their runner, so the test matrix no longer runs them a second time.

## [0.5.1] - 2026-10-03

### Changed

- The `[compat]` floors are raised to `GeometricEquations = "0.21.5"`,
  `GeometricSolutions = "0.6.6"` and `julia = "1.11"`, because GeometricBase 0.15 declares its
  stubs public and requires Julia 1.11.
- `test/Project.toml` no longer carries `[compat]` entries for ChebyshevTransforms,
  GeometricEquations, GeometricSolutions, LinearAlgebra and StaticArrays. They are dependencies of
  the root `Project.toml`, whose bounds the test environment applies already; an entry in
  `test/Project.toml` can only duplicate or narrow them. The test-only bounds of
  GeometricIntegrators and GeometricProblems stay. This replaces the copied bounds that the entry
  below describes, and fixes the known issue K1.
- The test suite follows the shared test convention of the JuliaGNI packages. Each test file
  mirrors the source file it tests (`test/<File>.jl` for `src/<File>.jl`); the tests of
  GeometricIntegrators integration and of the Makie extension are under `test/integration/`.
  `test/runtests.jl` runs the groups `core` and `slow`, and one `@safetestset` per file. The new
  `test/quality/aqua.jl` runs Aqua in `core`, and the new `test/quality/doctests.jl` runs the
  doctests in `slow`. Two test files fix their random seed. The test dependencies are in
  `test/Project.toml` only: the `[extras]` and `[targets]` sections of `Project.toml` are gone, and
  `test/Project.toml` gains Aqua and Documenter, and a `[compat]` section that gives
  ChebyshevTransforms, GeometricEquations, GeometricSolutions, LinearAlgebra and StaticArrays the
  bounds of the root `Project.toml`. `Project.toml` gains the `[compat]` entry
  `LinearAlgebra = "1"`, which Aqua requires. Every moved test file keeps its test count, the Aqua
  and Doctests testsets are new, and nothing under `src/` changed. `test/test_FirstFourierPlans.jl`,
  named in the entry below, is now `test/FirstFourierPlans.jl`.
- `test/test_FirstFourierPlans.jl` is now Unicode NFC-normalised. It stored `ḟ` as a base letter
  plus a combining mark, twice, inherited from macOS rather than chosen. Both occurrences are in
  comments, so the parsed code is untouched — but a `grep` pattern or an editor search typed in NFC
  now matches them, where before it silently matched nothing. The file is byte-equal to the NFC
  normalisation of its predecessor, and no string literal was affected. Nothing under `src/` was
  affected.

## [0.5.0] - 2026-07-24

This release moves `PoincareInvariants` onto the [JuliaGNI](https://github.com/JuliaGNI)
ecosystem and reworks the differential-form interface. It contains several breaking changes.

### Breaking

- **Migrated from the SciML ecosystem to JuliaGNI.** Dynamics are now described with
  [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) problems
  (`ODEProblem`, `HODEProblem`, `PODEProblem`, `IODEProblem`, `LODEProblem`) and integrated with
  [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl); solutions are
  `GeometricSolutions.EnsembleSolution`s. The `SciMLBase` and `CommonSolve` dependencies were
  removed and replaced by `GeometricEquations` and `GeometricSolutions`.
- **Integration entry point changed.** The old `solve(::PIEnsembleProblem, alg, ensemblealg)` is
  removed. Build the ensemble and integrate with GeometricIntegrators instead:
  `sol = integrate(PIEnsembleProblem(prob, pinv, init), method)`, then `compute!(pinv, sol)`.
- **`PIEnsembleProblem` argument order changed** from `PIEnsembleProblem(init, prob, pinv)` to
  `PIEnsembleProblem(prob, pinv, init)`.
- **Differential forms are now in-place.** A form is supplied as `form(out, t, z, p)` — it writes
  its value at the phase-space point `z` into the preallocated output `out` (a length-`D` vector
  for a one-form `ϑ`, a `D×D` matrix for a two-form `ω`) — rather than the previous
  value-returning `form(z, t, p)`. The argument order matches the forms exported by
  GeometricEquations/GeometricProblems (`ϑ(Θ, t, q, params)`, `ω(Ω, t, q, params)`), so a
  problem's own forms can be passed directly with no wrapper. A constant `ω::AbstractMatrix`
  (e.g. a `CanonicalSymplecticMatrix`) is still accepted and used as-is.
- **Canonical-form API changed.** Removed the value-returning `canonical_one_form` and
  `canonical_two_form`, and the lazy `CanonicalSymplecticVector`; added the in-place
  `canonical_one_form!`. `CanonicalSymplecticMatrix` is unchanged and remains the constant
  canonical two-form.
- **Julia 1.10 or newer is now required** (previously 1.6).

### Added

- Plotting via a Makie package extension: `plot_invariant`, `plot_loop` and `plot_surface`
  become available once a Makie backend (e.g. `CairoMakie`) is loaded.
- Documentation on the theory and implementation, a rewritten tutorial covering the in-place
  form interface with worked canonical and noncanonical examples, and a convergence study.
- Noncanonical examples built on `GeometricProblems` singular problems
  (`MasslessChargedParticleSingular`, `LotkaVolterra2dSingular`), whose one- and two-forms are
  taken directly from the `LODEProblem` via `functions(prob)`.

### Performance

- Forms are evaluated in place into a single reused `StaticArrays` buffer (`MVector`/`MMatrix`),
  so computing an invariant no longer allocates per sample point.

[0.5.0]: https://github.com/JuliaGNI/PoincareInvariants.jl/compare/v0.4.0...v0.5.0
