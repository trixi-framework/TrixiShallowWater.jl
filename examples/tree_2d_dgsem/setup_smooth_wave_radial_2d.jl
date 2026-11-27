using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# 2D version of the smooth-wave-with-friction test.
# unlike setup_smooth_wave_2d.jl (deliberately x-only), this version makes the wave profile radially
# symmetric, so that the y-direction terms of the moment equations (including the alpha-beta
# cross terms) and a 2D-aware shock-capturing indicator are evaluated with nonzero inputs.
# Deliberately built as an intermediate step before the dam break test: this isolates "does genuine 
# 2D coupling work correctly in a smooth setting" from "does shock-capturing work correctly under a real
# discontinuity" (setup_dam_break_2d.jl), so if something misbehaves later, it's possible to
# tell which of the two questions is actually responsible.
#
# Design choices:
# - The wave PROFILE (H) becomes radially symmetric: a function of r=sqrt(x^2+y^2) instead of
#   x alone, giving an expanding/contracting ring rather than a straight wavefront.
# - The MEAN FLOW (u_m, v_m) is not made radial but kept as a simple background drift in x only,
#   same as the original test, since there's no reason the background flow direction needs to
#   change just because the wave shape did.
# - alpha_2 and beta_2 are set equal (both -0.25, matching the original test's alpha_2), since
#   these correspond to the (now radially symmetric) wave profile in each direction, not to a
#   velocity direction the way stone_throw_radial's perturbation was.
# - Domain is the same square [-1,1]x[-1,1] as the original.  

equations = ShallowWaterMomentEquations2D(gravity = 1.0, H0 = 0.0, n_moments = 2)

function initial_condition_smooth_periodic_wave_radial_2d(x, t,
                                                          equations::Union{ShallowWaterMomentEquations2D,
                                                                           ShallowWaterLinearizedMomentEquations2D})
    # Radially symmetric wave profile: same functional form as the x-only test, with x[1]
    # replaced by r = sqrt(x1^2+x2^2)
    r = sqrt(x[1]^2 + x[2]^2)
    H = 1.0 + exp(3.0 * cos(pi * (r + 0.5))) / exp(4.0)

    # Mean flow kept simple (x-direction only) 
    v1 = 0.25
    v2 = 0.0

    # alpha_2 = beta_2, matching the radially symmetric wave profile in both directions
    # alpha_1 = beta_1 = 0, same as the original test's a[1]=0
    a = zeros(equations.n_moments)
    a[2] = -0.25
    c = zeros(equations.n_moments)
    c[2] = -0.25

    b = 0.0

    return prim2cons(SVector(H, v1, v2, a..., c..., b), equations)
end

initial_condition = initial_condition_smooth_periodic_wave_radial_2d

###############################################################################
# Get the DG approximation space

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

# 2D-aware indicator: the x-only test's u[2]^3  is blind to hv2, which never mattered
# there since hv2 was always exactly zero. That's no longer true here.
indicator_var(u, equations) = (u[2]^2 + u[3]^2)^1.5

# `basis` is meant to be overridden per run, matching the x-only test's convention.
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
                initial_refinement_level = 5,  
                periodicity = true)

# create the semi discretization object: same Newtonian slip friction as the original test
source_terms = TrixiShallowWater.source_term_bottom_friction
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    source_terms = source_terms,
                                    boundary_conditions = boundary_condition_periodic)
