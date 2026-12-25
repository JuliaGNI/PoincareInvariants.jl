using PoincareInvariants
using GeometricIntegrators
using GeometricProblems.HarmonicOscillator
using GeometricSolutions: EnsembleSolution, nstore, ntime
using CairoMakie   # loads Makie, activating PoincareInvariantsMakieExt
using Test

# small canonical problem for a quick smoke test of the plotting extension
probh = hodeproblem([0.0], [0.0]; timespan = (0.0, 1.0), timestep = 0.2)

init1 = ϕ -> (0.5 * sinpi(2ϕ), 0.5 * cospi(2ϕ))
init2 = (x, y) -> (x - 0.5, y - 0.5)

pi1 = CanonicalFirstPI{Float64, 2}(50)
sol1 = integrate(PIEnsembleProblem(probh, pi1, init1), PartitionedGauss(1))

pi2 = CanonicalSecondPI{Float64, 2}(100)
sol2 = integrate(PIEnsembleProblem(probh, pi2, init2), PartitionedGauss(1))

grid = CanonicalSecondPI{Float64, 2}((7, 7), SecondFinDiffPlan)
solg = integrate(PIEnsembleProblem(probh, grid, init2), PartitionedGauss(1))

@testset "invariant error plots" begin
    @test plot_invariant(pi1, sol1) isa Figure
    @test plot_invariant(pi2, sol2; title = "second") isa Figure
    @test plot_invariant(pi1, "a" => sol1, "b" => sol1) isa Figure
end

@testset "advected loop and surface" begin
    @test plot_loop(sol1) isa Figure
    @test plot_surface(grid, solg) isa Figure
end

@testset "subsampled EnsembleSolution (nstore < ntime)" begin
    makie_ext = Base.get_extension(PoincareInvariants, :PoincareInvariantsMakieExt)
    @test makie_ext isa Module

    # ExplicitEuler is non-symplectic, so the invariant drifts monotonically and
    # subsampled slices differ from both the initial value and a unit-stride prefix.
    prob_ode = odeproblem([0.0, 0.0]; timespan = (0.0, 1.0), timestep = 0.1)
    ens_ode = PIEnsembleProblem(prob_ode, pi1, init1)
    sol_full = integrate(ens_ode, ExplicitEuler())
    Is_full = compute!(pi1, sol_full)

    # divisible stride (step = 2, ntime = 10 => nstore = 5)
    sol_sub = EnsembleSolution(ens_ode, 2)
    for (j, member) in enumerate(ens_ode)
        integrate!(sol_sub[j], GeometricIntegrator(member, ExplicitEuler()))
    end
    @test nstore(sol_sub[1]) == 5
    @test ntime(sol_sub[1]) == 10

    Is_sub = compute!(pi1, sol_sub)
    @test length(Is_sub) == nstore(sol_sub[1]) + 1
    @test Is_sub ≈ Is_full[1:2:end] rtol = 8 * eps(Float64)
    @test !isapprox(Is_sub, Is_full[1:6]; rtol = 8 * eps(Float64))
    @test makie_ext.saved_times(sol_sub) ≈ 0.0:0.2:1.0 rtol = 8 * eps(Float64)
    @test makie_ext.timeslices(sol_sub, 4) == [0, 2, 3, 5]

    @test plot_invariant(pi1, sol_sub) isa Figure
    @test plot_loop(sol_sub; nsteps = 4) isa Figure

    # non-divisible stride (step = 3, ntime = 10 => nstore = 3)
    sol_nd = EnsembleSolution(ens_ode, 3)
    for (j, member) in enumerate(ens_ode)
        integrate!(sol_nd[j], GeometricIntegrator(member, ExplicitEuler()))
    end
    @test nstore(sol_nd[1]) == 3
    @test ntime(sol_nd[1]) == 10

    Is_nd = compute!(pi1, sol_nd)
    @test length(Is_nd) == nstore(sol_nd[1]) + 1
    @test Is_nd ≈ Is_full[1:3:10] rtol = 8 * eps(Float64)
    @test !isapprox(Is_nd, Is_full[1:4]; rtol = 8 * eps(Float64))
    @test makie_ext.saved_times(sol_nd) ≈ 0.0:0.3:0.9 rtol = 8 * eps(Float64)
    @test makie_ext.timeslices(sol_nd, 4) == [0, 1, 2, 3]

    @test plot_invariant(pi1, sol_nd) isa Figure
    @test plot_loop(sol_nd) isa Figure

    prob_sub = hodeproblem([0.0], [0.0]; timespan = (0.0, 1.0), timestep = 0.1)
    ensg_sub = PIEnsembleProblem(prob_sub, grid, init2)
    solg_sub = EnsembleSolution(ensg_sub, 2)
    for (j, member) in enumerate(ensg_sub)
        integrate!(solg_sub[j], GeometricIntegrator(member, PartitionedGauss(1)))
    end
    @test plot_surface(grid, solg_sub; nsteps = 4) isa Figure
end
