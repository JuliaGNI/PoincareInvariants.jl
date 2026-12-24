# Known issues

Defects found in review and not fixed in the change that found them.

### K4 · `compute!` throws for an `EnsembleSolution` that stores only every `step`-th state.

- **location:** `src/PoincareInvariants.jl` `map(0:ntime(m1)) do i`
- **evidence:** The loop runs over all time steps, `ntime`, and not over the stored ones, `nstore`.
  For an ensemble problem `ens` with 10 time steps and a first invariant `pinv`:

  ```julia
  sol = EnsembleSolution(ens, 2)  # nstore = 5, ntime = 10
  compute!(pinv, sol)             # BoundsError: ... 6-element OffsetArray ... at index [6]
  ```

  It throws with GeometricSolutions 0.7.4 and 0.8.0. `integrate` of an ensemble problem stores every
  step (GeometricIntegratorsBase 0.7.7), so only a solution built by hand reaches it. The plotting
  extension uses `ntime` in the same way, in `ext/PoincareInvariantsMakieExt.jl`
  `saved_times(sol) = ` and `ext/PoincareInvariantsMakieExt.jl` `timeslices(sol, nsteps) = `; these
  two were read and not run.
- **kind:** defect
- **found:** 2026-12-24
