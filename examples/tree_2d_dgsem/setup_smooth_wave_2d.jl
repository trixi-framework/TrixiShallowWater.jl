using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# Setup-only file for the smooth-wave-with-friction test (Example 1): builds mesh,
# equations, solver, and `semi`, and nothing else, no tspan, no callbacks, no solve().
# Shared by elixir_shallowwater_moments_smooth_wave_2d.jl (the actual run) and the
# restart-based plotting script, same reasoning as setup_stone_throw_2d.jl: this lets
# plotting scripts rebuild `semi` without ever constructing AnalysisCallback, so replotting
# never touches analysis.dat.

equations = ShallowWaterMomentEquations2D(gravity = 1.0, H0 = 0.0, n_moments = 2)

# Initial condition with a smooth wave in a periodic domain. See section 4.2 in:
#   Julian Koellermeier and Marvin Rominger (2020)
#   "Analysis and Numerical Simulation of Hyperbolic Shallow Water Moment Equations"
#   [DOI: 10.4208/cicp.OA-2019-0065](https://doi.org/10.4208/cicp.OA-2019-0065)
function initial_condition_smooth_periodic_wave_2d(x, t,
                                                   equations::Union{ShallowWaterMomentEquations2D,
                                                                    ShallowWaterLinearizedMomentEquations2D})
    # Same x-only dependence as the lake-at-rest test's first pass: the wave is a direct
    # function of x[1] alone (v2=0, c=0 everywhere), so this is a "stack of 1D problems" in y,
    # letting the y=0 slice compare directly against the 1D reference solution.
    H = 1.0 + exp(3.0 * cos(pi * (x[1] + 0.5))) / exp(4.0)
    v1 = 0.25
    v2 = 0.0
    a = zeros(equations.n_moments)
    a[2] = -0.25
    c = zeros(equations.n_moments)

    b = 0.0

    return prim2cons(SVector(H, v1, v2, a..., c..., b), equations)
end

initial_condition = initial_condition_smooth_periodic_wave_2d

###############################################################################
# Get the DG approximation space

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

indicator_var(u, equations) = u[2]^3

# `basis` is meant to be overridden per run (matching plot_figure_1.jl's `trixi_include(...,
# basis=LobattoLegendreBasis(polydeg))` pattern), default here matches the 1D file's own
# default (polydeg=2).
basis = LobattoLegendreBasis(2)
indicator_sc = IndicatorHennemannGassner(equations, basis,
                                         alpha_max = 0.5,
                                         alpha_min = 0.001,
                                         alpha_smooth = true,
                                         variable = indicator_var)

volume_integral = VolumeIntegralShockCapturingHG(indicator_sc;
                                                 volume_flux_dg = volume_flux,
                                                 volume_flux_fv = surface_flux)

solver = DGSEM(basis, surface_flux, volume_integral)

###############################################################################
# Create the TreeMesh for the domain [-1, 1] x [-1, 1]

coordinates_min = (-1.0, -1.0)
coordinates_max = (1.0, 1.0)

mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 8, # matches the 1D paper's literal K=256 default
                                              # (used as-is by Figures 1 and 3, Figure 2
                                              # overrides this directly in its own run script).
                periodicity = true)

# create the semi discretization object
source_terms = TrixiShallowWater.source_term_bottom_friction
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    source_terms = source_terms,
                                    boundary_conditions = boundary_condition_periodic)