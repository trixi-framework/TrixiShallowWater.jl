using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# Setup-only file for the 2D lake-at-rest (stone throw) test: builds mesh, equations, solver,
# and `semi`, and nothing else, no tspan, no callbacks, no solve(). Shared by both
# elixir_shallowwater_moments_stone_throw_2d.jl (the actual run) and every restart-based
# plotting script (which only ever need `semi` to interpret a saved restart file, never an
# actual solve). Keeping this separate is what lets plotting scripts rebuild `semi` without
# ever constructing AnalysisCallback  and silently wiping analysis.dat every
# time a plotting script "reloaded" the restart file.

equations = ShallowWaterMomentEquations2D(gravity = 9.812, H0 = 1.75, n_moments = 2)


function initial_condition_stone_throw_2d(x, t,
                                          equations::Union{ShallowWaterMomentEquations2D,
                                                           ShallowWaterLinearizedMomentEquations2D})
    # Initial lake-at-rest configuration
    H = 1.75
    v1 = 0.0
    v2 = 0.0
    a = zeros(equations.n_moments)
    c = zeros(equations.n_moments)

    # Set discontinuous velocity / moments: same x-only perturbation pattern as the 1D
    # test (independent of y), so the initial data is a "stack of 1D problems". this is a
    # deliberately simple first 2D test to confirm the 2D solver reproduces 1D-consistent
    # behavior before adding a genuinely 2D perturbation.
    eps = 1e-3
    if x[1] >= -1.0 && x[1] <= 0.0
        v1 = eps
        a = eps * ones(equations.n_moments)
    elseif x[1] > 0.0 && x[1] <= 1.0
        v1 = -eps
        a = -eps * ones(equations.n_moments)
    end

    # Bottom topography depends on x only, b(x) = exp(-x^2/2) as in the 1D test, so that the
    # whole configuration is y-independent and reduces exactly to the 1D problem. 
    b = exp(-0.5 * x[1]^2)

    h = H - b

    return SVector(h, h * v1, h * v2, (h * a)..., (h * c)..., b)
end

initial_condition = initial_condition_stone_throw_2d

###############################################################################
# Get the DG approximation space

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

# NOTE: u[2] (=hv1) alone as the shock-capturing indicator mirrors the 1D elixir's choice.
# This is sufficient here because the data is y-independent, so hv2 is identically zero. The
# radial test (setup_stone_throw_radial_2d.jl) uses an isotropic indicator instead.
indicator_var(u, equations) = u[2]^3
basis = LobattoLegendreBasis(1)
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
# Create the TreeMesh for the domain [-4, 4] x [-4, 4]

coordinates_min = (-4.0, -4.0)
coordinates_max = (4.0, 4.0)

mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 6, # 2^refinement_level per direction 
                                              # matching the 1D test's level=6 for direct
                                              # comparability.
                periodicity = true)

# create the semi discretization object
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    boundary_conditions = boundary_condition_periodic)