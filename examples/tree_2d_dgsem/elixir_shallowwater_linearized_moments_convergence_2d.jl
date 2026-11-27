using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater
using Symbolics
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# Semidiscretization of the 2D shallow water linearized moment equations to test convergence
# against a manufactured solution. Direct 2D extension of
# elixir_shallowwater_linearized_moments_convergence.jl from the 1D reproducibility repository
# (Careaga, Ersing, Winters zenodo.org/records/20441641), i.e. Example 3 ("Accuracy tests")
# of the 1D paper, generalized to depend on both x and y.

equations = ShallowWaterLinearizedMomentEquations2D(gravity = 9.81, n_moments = 2)

### Create manufactured solution for method of manufactured solutions (MMS)
@variables x_sym[1:2], t_sym, g

# Define Differentials
Dt, Dx, Dy = Differential(t_sym), Differential(x_sym[1]), Differential(x_sym[2])

## Initial condition
###############################################################################
# Primitive Variables. Bathymetry, height, and velocities all depend on both x and y so the
# test exercises both directions' fluxes and nonconservative terms, not just one
# direction carried along unchanged. period-matched to the domain [0,sqrt(2)] x [0,sqrt(2)],
# same normalization as the 1D test's b(x), H(x,t).
H = 7 + cos(sqrt(2) * 2 * pi * x_sym[1]) * cos(sqrt(2) * 2 * pi * x_sym[2]) * cos(2 * pi * t_sym)
v1 = 0.5
v2 = 0.3
btopo = 2 + 0.5 * sinpi(sqrt(2) * x_sym[1]) * sinpi(sqrt(2) * x_sym[2])
h = H - btopo
a = [1 for i in 1:(equations.n_moments)]   # alpha_i, constant
c = [1 for i in 1:(equations.n_moments)]   # beta_i, constant

init = [H, v1, v2, a..., c..., btopo]

## PDE
###############################################################################
# Precompute the moment sums (Psi_aa, Psi_bb, Psi_ab)
sum_alpha = sum(h * a[j]^2 / (2j + 1) for j in 1:(equations.n_moments))
sum_beta = sum(h * c[j]^2 / (2j + 1) for j in 1:(equations.n_moments))
sum_alphabeta = sum(h * a[j] * c[j] / (2j + 1) for j in 1:(equations.n_moments))

# Additional moment equations. 
D = [Dx(h * a[i]) + Dy(h * c[i]) for i in 1:(equations.n_moments)]

mom_eqs_alpha = [Dt(h * a[i]) + Dx(2 * h * v1 * a[i]) + Dy(h * v1 * c[i] + h * v2 * a[i]) -
                 v1 * D[i]
                 for i in 1:(equations.n_moments)]

mom_eqs_beta = [Dt(h * c[i]) + Dx(h * v1 * c[i] + h * v2 * a[i]) + Dy(2 * h * v2 * c[i]) -
                v2 * D[i]
                for i in 1:(equations.n_moments)]

# PDE Source Terms. The g*h*Dx(h+b) / g*h*Dy(h+b) terms algebraically fold in the g*h^2/2
# pressure contribution's own derivative, matching how the 1D elixir writes its momentum
# equation ( g*h*Dx(h+b) = Dx(g*h^2/2) + g*h*Dx(b)).
eqs = [
    Dt(h) + Dx(h * v1) + Dy(h * v2),
    Dt(h * v1) + Dx(h * v1^2 + sum_alpha) + Dy(h * v1 * v2 + sum_alphabeta) +
    g * h * Dx(h + btopo),
    Dt(h * v2) + Dx(h * v1 * v2 + sum_alphabeta) + Dy(h * v2^2 + sum_beta) +
    g * h * Dy(h + btopo),
    mom_eqs_alpha...,
    mom_eqs_beta...,
    0
]

## Create the functions for the manufactured solution
########################################################################################
# Expand derivatives
du_exprs = expand_derivatives.(eqs)

 
# Built as one compiled function returning all outputs at once (`build_function` on the whole
# expression array, the standard Symbolics.jl idiom for multi-output functions) rather than one
# separate function per equation. 
# `const` makes the resulting function properly type-stable (needed for correctness under multithreading)
# the `@isdefined` guard is required because `convergence_test` re-includes this file once per
# refinement level, and redeclaring the same `const` twice in one session is an error.

if !@isdefined(du_func_oop)
    const du_func_oop = build_function(du_exprs, x_sym, t_sym, g, expression = Val(false))[1]
end
if !@isdefined(init_func_oop)
    const init_func_oop = build_function(init, x_sym, t_sym, expression = Val(false))[1]
end

function initial_condition_convergence_2d(x, t,
                                          equations::ShallowWaterLinearizedMomentEquations2D)
    prim = SVector{2 * equations.n_moments + 4, Float64}(init_func_oop(x, t))
    return prim2cons(prim, equations)
end

function source_terms_convergence_2d(u, x, t,
                                     equations::ShallowWaterLinearizedMomentEquations2D)
    g_local = equations.gravity
    return SVector{2 * equations.n_moments + 4, Float64}(du_func_oop(x, t, g_local))
end

initial_condition = initial_condition_convergence_2d

###############################################################################
# Get the DG approximation space
volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)
solver = DGSEM(polydeg = 3,
               surface_flux = surface_flux,
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))

###############################################################################
# Get the TreeMesh and setup a periodic mesh

coordinates_min = (0.0, 0.0)
coordinates_max = (sqrt(2.0), sqrt(2.0))
mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 4, # iterations starting point (K=2^4), combined with 
                                              # iterations=7 in the driver script (run_convergence_incremental_2d.jl),
                                              # reaches K=2^10 like the 1d paper.
                                              # WARNING: 2^10 per direction in 2D is ~1 million
                                              # elements which are vastly more expensive than 1D's
                                              # K=2^10 (just 1024 elements)
                                              # initial_refinement_level must match the BASE_LEVEL in 
                                              # run_convergence_incremental_2d.jl, or the recorded results 
                                              # will be mis-labeled.
                periodicity = true)

# create the semi discretization object
semi = SemidiscretizationHyperbolic(mesh,
                                    equations,
                                    initial_condition,
                                    solver,
                                    source_terms = source_terms_convergence_2d,
                                    boundary_conditions = boundary_condition_periodic)

###############################################################################
# ODE solvers, callbacks etc.

tspan = (0.0, 0.05)
ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()
 
# Every elixir type gets its own non-colliding default instead of the generic "out", this avoids accidental overwrites if multiple elixirs are run in the same directory.
output_directory = "out_convergence_linear"

analysis_interval = 500
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory)   # writes analysis.dat, avoiding world-age problems: read the FILE afterward instead of calling this dynamically-created object directly

alive_callback = AliveCallback(analysis_interval = analysis_interval)

save_solution = SaveSolutionCallback(interval = 200,
                                     save_initial_solution = true,
                                     save_final_solution = true,
                                     output_directory = output_directory)

callbacks = CallbackSet(summary_callback, analysis_callback, alive_callback, save_solution)

###############################################################################
# run the simulation

# use a Runge-Kutta method with fixed step size
sol = solve(ode,
            CarpenterKennedy2N54(williamson_condition = false);
            dt = 1e-5,
            ode_default_options()...,
            callback = callbacks,);