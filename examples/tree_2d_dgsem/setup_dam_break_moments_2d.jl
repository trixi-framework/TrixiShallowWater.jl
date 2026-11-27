using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# Second variant of the circular dam break: identical to setup_dam_break_2d.jl in every way
# except the initial moments, which are a spatially uniform nonzero value here instead of
# zero.


equations = ShallowWaterMomentEquations2D(gravity = 9.812, H0 = 0.0, n_moments = 2)

function initial_condition_dam_break_moments_2d(x, t,
                                                equations::Union{ShallowWaterMomentEquations2D,
                                                                 ShallowWaterLinearizedMomentEquations2D})
    # Same height discontinuity as setup_dam_break_2d.jl
    r = sqrt(x[1]^2 + x[2]^2)
    h = r <= 1.0 ? 2.0 : 1.0

    v1 = 0.0
    v2 = 0.0

    # The one deliberate difference from setup_dam_break_2d.jl: a spatially uniform, nonzero
    # second moment, everywhere in the domain, independent of the height jump's location, so
    # any spatial structure that develops in alpha_2/beta_2 later can be attributed to the
    # shock's own dynamics dragging on this initially-flat field.
    a = zeros(equations.n_moments)
    a[2] = -0.25
    c = zeros(equations.n_moments)
    c[2] = -0.25

    b = 0.0

    return SVector(h, h * v1, h * v2, (h * a)..., (h * c)..., b)
end

initial_condition = initial_condition_dam_break_moments_2d

###############################################################################
# Get the DG approximation space: identical to setup_dam_break_2d.jl

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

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
# Same domain/resolution as setup_dam_break_2d.jl, for a direct comparison

coordinates_min = (-4.0, -4.0)
coordinates_max = (4.0, 4.0)

mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 6,
                periodicity = true)

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    boundary_conditions = boundary_condition_periodic)
