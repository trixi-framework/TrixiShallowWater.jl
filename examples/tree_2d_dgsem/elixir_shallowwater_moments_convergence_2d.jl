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
# Semidiscretization of the 2D full nonlinear shallow water moment equations (SWME)
# to test convergence against a manufactured solution. Counterpart to
# elixir_shallowwater_linearized_moments_convergence_2d.jl.
#
# The moment equations here include the A_ijk/B_ijk tensor-coupling terms the linearized model
# drops entirely 
equations = ShallowWaterMomentEquations2D(gravity = 9.81, n_moments = 2)

### Create manufactured solution for method of manufactured solutions (MMS)

@variables x_sym[1:2], t_sym, g

# Define Differentials
Dt, Dx, Dy = Differential(t_sym), Differential(x_sym[1]), Differential(x_sym[2])

## Initial condition
###############################################################################
# Same manufactured solution as the linearized elixir: same H, v1, v2, btopo, and constant
# alpha_i=beta_i=1. 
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

# Nonlinear tensor-coupling flux terms (A_ijk), one per moment index i.  
A_alphaalpha = [h * sum(equations.A[i, j, k] * a[j] * a[k]
                        for j in 1:(equations.n_moments), k in 1:(equations.n_moments))
                for i in 1:(equations.n_moments)]
A_alphabeta = [h * sum(equations.A[i, j, k] * a[j] * c[k]
                       for j in 1:(equations.n_moments), k in 1:(equations.n_moments))
               for i in 1:(equations.n_moments)]
A_betabeta = [h * sum(equations.A[i, j, k] * c[j] * c[k]
                      for j in 1:(equations.n_moments), k in 1:(equations.n_moments))
              for i in 1:(equations.n_moments)]

# D_i = Dx(h*a[i]) + Dy(h*c[i]) is the nonconservative divergence term, same as the linearized
# model. B_alpha/B_beta are the ADDITIONAL nonlinear nonconservative terms
D = [Dx(h * a[i]) + Dy(h * c[i]) for i in 1:(equations.n_moments)]

B_alpha = [sum(equations.B[i, j, k] * a[k] * D[j]
              for j in 1:(equations.n_moments), k in 1:(equations.n_moments))
          for i in 1:(equations.n_moments)]
B_beta = [sum(equations.B[i, j, k] * c[k] * D[j]
             for j in 1:(equations.n_moments), k in 1:(equations.n_moments))
         for i in 1:(equations.n_moments)]

# Moment equations 
mom_eqs_alpha = [Dt(h * a[i]) + Dx(2 * h * v1 * a[i] + A_alphaalpha[i]) +
                 Dy(h * v1 * c[i] + h * v2 * a[i] + A_alphabeta[i]) -
                 v1 * D[i] + B_alpha[i]
                 for i in 1:(equations.n_moments)]

mom_eqs_beta = [Dt(h * c[i]) + Dx(h * v1 * c[i] + h * v2 * a[i] + A_alphabeta[i]) +
                Dy(2 * h * v2 * c[i] + A_betabeta[i]) -
                v2 * D[i] + B_beta[i]
                for i in 1:(equations.n_moments)]

# PDE Source Terms.  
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

if !@isdefined(du_func_oop)
    const du_func_oop = build_function(du_exprs, x_sym, t_sym, g, expression = Val(false))[1]
end
if !@isdefined(init_func_oop)
    const init_func_oop = build_function(init, x_sym, t_sym, expression = Val(false))[1]
end

function initial_condition_convergence_2d(x, t, equations::ShallowWaterMomentEquations2D)
    prim = SVector{2 * equations.n_moments + 4, Float64}(init_func_oop(x, t))
    return prim2cons(prim, equations)
end

function source_terms_convergence_2d(u, x, t, equations::ShallowWaterMomentEquations2D)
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
                initial_refinement_level = 4, # matches the thesis' Table 1 iteration starting point
                                              # (K=2^4), combined with ITERATIONS=7 in the
                                              # driver script, reaches K=2^10 like the paper.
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

# Every elixir type gets its own non-colliding default to avoid accidental overwrites if multiple elixirs are run in the same directory.
output_directory = "out_convergence_nonlinear"

analysis_interval = 500
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory)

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