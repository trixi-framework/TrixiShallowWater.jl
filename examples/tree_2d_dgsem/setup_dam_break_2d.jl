using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# Circular dam break: a standard 2D shallow water benchmark
# This test has no bathymetry at all and starts from a O(1) discontinuity in h itself 
# deeper water in a disk at the origin, shallower water everywhere else, both initially at rest. 
# This produces a real, strong 2D structure (an outward-moving shock plus an inward-moving rarefaction
# wave), and is the first test in this project to seriously exercise the shock-capturing indicator 
# against an actual shock, rather than a small, smooth perturbation.


equations = ShallowWaterMomentEquations2D(gravity = 9.812, H0 = 0.0, n_moments = 2)

function initial_condition_dam_break_2d(x, t,
                                        equations::Union{ShallowWaterMomentEquations2D,
                                                         ShallowWaterLinearizedMomentEquations2D})
    # Deeper water (h=2) inside a disk of radius 1 at the origin, shallower water (h=1)
    # everywhere else. Both initially at rest, no initial moment perturbation (a=c=0). Flat
    # bottom (b=0): this test is about the shock-capturing scheme's response to a genuine
    # discontinuity, not well-balancedness, so bathymetry is deliberately left out to avoid
    # conflating the two questions.
    r = sqrt(x[1]^2 + x[2]^2)
    h = r <= 1.0 ? 2.0 : 1.0

    v1 = 0.0
    v2 = 0.0
    a = zeros(equations.n_moments)
    c = zeros(equations.n_moments)
    b = 0.0

    return SVector(h, h * v1, h * v2, (h * a)..., (h * c)..., b)
end

initial_condition = initial_condition_dam_break_2d

###############################################################################
# Get the DG approximation space

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

# Same 2D-aware indicator as setup_stone_throw_radial_2d.jl 
# This test is precisely the case that indicator needed to exist for: a real shock, not a
# small perturbation.
indicator_var(u, equations) = (u[2]^2 + u[3]^2)^1.5
basis = LobattoLegendreBasis(3)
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
# Create the TreeMesh for the domain [-4, 4] x [-4, 4], same domain as the radial
# lake-at-rest test, for consistency. Wave speed here is sqrt(g*h) = sqrt(9.812*2) ~ 4.4, so
# the outward shock reaches the domain boundary (distance 3 from the initial disk edge) at
# t ~ 0.7. The final time t=1.5 is chosen so that the run shows both the clean initial shock
# and rarefaction (t=0.5) and the resulting periodic self-interaction (t=1.0 to 1.5), which
# appears as a square-symmetric pattern in H, u_m and v_m.

coordinates_min = (-4.0, -4.0)
coordinates_max = (4.0, 4.0)

mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 6,
                periodicity = true)

# create the semi discretization object
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    boundary_conditions = boundary_condition_periodic)
