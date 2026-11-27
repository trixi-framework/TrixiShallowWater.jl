using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# Comparison against the exact stationary solution of the hydrostatic Euler system given
# in Proposition 3.1 of:
#   Anne-Cecile Boulanger, Marie-Odile Bristeau, Jacques Sainte-Marie (2013)
#   Analytical solutions for the free surface hydrostatic Euler equations
#   Commun. Math. Sci. 11(4), pp. 993-1010
#
# The exact solution is for the full, continuous-z hydrostatic Euler system (a single
# vertical (x,z) slice), not for SWME directly. SWME only ever stores a depth-averaged
# velocity plus a handful of moments describing the vertical profile shape, so there is no
# direct notion of "SWME's exact solution" to compare against. Instead, this test:
#   1. Projects the exact velocity profile onto SWME's own moment basis (shifted Legendre
#      polynomials) to get the initial condition SWME should use to represent this profile as
#      faithfully as its N-moment truncation allows.
#   2. Runs SWME from that initial condition.
#   3. Compares SWME's own surface velocity (u_m + sum_i alpha_i*(-1)^i, using the identity
#      phi_i(1)=(-1)^i for these basis functions) against the exact solution's surface value 
#      which, since the exact solution is STATIONARY, never changes, making this a clean
#      "does the discrete scheme preserve a genuinely non-trivial, velocity-bearing steady
#      state" test, complementary to the lake-at-rest tests (which use a trivial, at-rest
#      steady state).
#
# y-independent (v_m=beta_i=0 throughout): the exact solution itself is inherently 2D in
# (x,z), with no y-dependence, so this is the direct comparison. 

# N=2 and N=4 give the same errors for this test.
equations = ShallowWaterMomentEquations2D(gravity = 9.812, H0 = 0.0, n_moments = 4)

if !@isdefined(HE_ALPHA)
    const HE_ALPHA = 0.05
end
if !@isdefined(HE_BETA)
    const HE_BETA = 1.0
end
if !@isdefined(HE_ZBAR)
    const HE_ZBAR = 0.0
end

@inline H0_profile(x1) = 1.0 + 0.1 * sin(2 * pi * x1)

# Topography, Eq. (3.8): zb = zbar - H0 - alpha^2*beta^2/(2*g*sin^2(beta*H0)) extracted as
# its own named function (rather than computed inline) so the plotting script can use the
# exact same formula for its reference curve.
@inline function zb_profile(x1, gravity)
    H = H0_profile(x1)
    correction = HE_ALPHA^2 * HE_BETA^2 / (2 * gravity * sin(HE_BETA * H)^2)
    return HE_ZBAR - H - correction
end

# Exact velocity profile at horizontal position x1, rescaled depth xi in [0,1] (Eq. (3.9) of
# the paper, with z-zb = xi*H substituted in)
@inline function u_exact_profile(x1, xi)
    H = H0_profile(x1)
    return (HE_ALPHA * HE_BETA / sin(HE_BETA * H)) * cos(HE_BETA * H * xi)
end

# Numerically project (u_exact_profile - u_m) onto the i-th shifted Legendre polynomial, using
# the same basis functions and quadrature machinery already defined in
# moment_matrices_temp.jl (shifted_legendre_polynomial_and_derivative, gauss_nodes_weights) 
# guarantees consistency with the basis SWME itself actually uses, rather than an independent
# reimplementation that could silently drift out of sync with it.
function project_alpha_i(x1, i, u_m)
    M = 10   # enough nodes for this smooth integrand
    nodes, weights = gauss_nodes_weights(M)
    integral = 0.0
    for m in 1:M
        xi = 0.5 * (nodes[m] + 1)   # map [-1,1] -> [0,1]
        phi_i, _ = shifted_legendre_polynomial_and_derivative(i, xi)
        integral += (u_exact_profile(x1, xi) - u_m) * phi_i * weights[m] * 0.5
    end
    return (2 * i + 1) * integral
end

function initial_condition_hydrostatic_euler_2d(x, t,
                                                equations::Union{ShallowWaterMomentEquations2D,
                                                                 ShallowWaterLinearizedMomentEquations2D})
    x1 = x[1]
    H = H0_profile(x1)   # H here is the depth (matches the paper's H_0), not the total
                        # surface height

    g = equations.gravity
    b = zb_profile(x1, g)

    eta = H + b  # prim2cons needs the total surface height, not the depth alone

    v1 = HE_ALPHA / H   # depth-averaged velocity, u_m = alpha/H (derived analytically from
                        # integrating the exact profile)
    v2 = 0.0

    a = zeros(equations.n_moments)
    for i in 1:equations.n_moments
        a[i] = project_alpha_i(x1, i, v1)
    end
    c = zeros(equations.n_moments)   # y-independent: beta_i = 0

    return prim2cons(SVector(eta, v1, v2, a..., c..., b), equations)
end

initial_condition = initial_condition_hydrostatic_euler_2d

###############################################################################
# Get the DG approximation space: smooth stationary solution, no shock-capturing needed.

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

basis = LobattoLegendreBasis(3)
solver = DGSEM(basis, surface_flux, VolumeIntegralFluxDifferencing(volume_flux))

###############################################################################
# Domain x in [0,1] matches H_0(x)'s period exactly, so periodic BCs introduce no
# discontinuity. y-extent is arbitrary since nothing varies in y

coordinates_min = (0.0, 0.0)
coordinates_max = (1.0, 1.0)

mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 4, # K=16 per direction
                periodicity = true)

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    boundary_conditions = boundary_condition_periodic)