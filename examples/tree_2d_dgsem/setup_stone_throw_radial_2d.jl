using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# 2D lake-at-rest test as an extension of setup_stone_throw_2d.jl  
# This version perturbs radially in both directions, uses radially symmetric bathymetry,
# and a shock-capturing indicator that actually looks at both momentum components. 
# This is Example 4 (two-dimensional case) of the thesis. It evaluates the alpha-beta cross 
# terms of the moment equations and the 2D-aware indicator with nonzero inputs, 
# which the x-only test cannot do.


equations = ShallowWaterMomentEquations2D(gravity = 9.812, H0 = 1.75, n_moments = 2)

function initial_condition_stone_throw_radial_2d(x, t,
                                                 equations::Union{ShallowWaterMomentEquations2D,
                                                                  ShallowWaterLinearizedMomentEquations2D})
    # Initial lake-at-rest configuration
    H = 1.75
    v1 = 0.0
    v2 = 0.0
    a = zeros(equations.n_moments)
    c = zeros(equations.n_moments)

    # Radial perturbation: within a disk of radius 1 (same spatial extent as the x-only test's
    # combined band width), give the water an inward radial velocity of magnitude eps as a
    # direct 2D generalization of the x-only test's converging-from-both-sides pattern (there,
    # x in [-1,0] gets v1=+eps (pointing toward the origin from the left) and x in (0,1] gets
    # v1=-eps (pointing toward the origin from the right), here, every point in the disk gets
    # velocity pointing toward the origin, from whichever direction it's actually in). 
    # alpha (a) carries the x-component, beta (c) carries the y-component, matching how those blocks
    # are tied to the x- and y-momentum equations respectively.
    eps = 1e-3
    r = sqrt(x[1]^2 + x[2]^2)
    if 0 < r <= 1.0
        nx = x[1] / r   # unit radial direction components
        ny = x[2] / r
        v1 = -eps * nx
        v2 = -eps * ny
        a = fill(-eps * nx, equations.n_moments)
        c = fill(-eps * ny, equations.n_moments)
    end
    # r == 0 exactly: leave everything at zero (single grid point at most, negligible, and
    # avoids a 0/0 division for the unit radial direction there)

    # Radially symmetric bottom topography, matching the domain's own radial symmetry 
    # b(x) = exp(-0.5*(x1^2+x2^2)), peak 1 at the origin
    b = exp(-0.5 * (x[1]^2 + x[2]^2))

    h = H - b

    return SVector(h, h * v1, h * v2, (h * a)..., (h * c)..., b)
end

initial_condition = initial_condition_stone_throw_radial_2d

###############################################################################
# Get the DG approximation space

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

# Indicator: the x-only test's indicator, u[2]^3, only looks at hv1. That is sufficient there
# because hv2 is identically zero, but not here. The combined momentum magnitude
# (hv1^2+hv2^2)^(3/2) is isotropic (rotation-invariant) and sensitive to structure in either
# direction. The power 3/2 keeps the same overall degree as u[2]^3 (both are degree 3 in the
# momentum components). 
indicator_var(u, equations) = (u[2]^2 + u[3]^2)^1.5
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
# Create the TreeMesh for the domain [-4, 4] x [-4, 4], same domain/resolution as the x-only test

coordinates_min = (-4.0, -4.0)
coordinates_max = (4.0, 4.0)

mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 6,  
                periodicity = true)

# create the semi discretization object
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    boundary_conditions = boundary_condition_periodic)