using Trixi
using TrixiShallowWater
using Static: True, False
using StaticArrays: SVector, MVector, @SMatrix, SMatrix, MArray, SArray
using MuladdMacro: @muladd
using LinearAlgebra: diagm

include("../src/equations/equations_temp.jl")
include("../src/equations/moment_matrices_temp.jl")

###############################################################################
# (x,y)-varying extension to setup_hydrostatic_euler_2d.jl, using the general 3D
# extension given in Section 4 of Boulanger, Bristeau & Sainte-Marie (2013) (Eqs. 4.1-4.10),
# with the specific parameter choice from their own worked example in Section 5.4
# (alpha1=1, alpha2=2, beta=1, H0(xi)=1+0.3*sin(xi)). Unlike setup_hydrostatic_euler_2d.jl,
# both u_m and v_m are genuinely active here, and both depend on the combined coordinate
# xi = alpha1*x + alpha2*y rather than x alone.
#
# Domain: [0,2*pi] x [0,2*pi] (a square, as Trixi's TreeMesh requires), chosen so that
# xi=x+2y is exactly periodic on both boundaries (Lx=2*pi and alpha2*Ly=2*(2*pi)=4*pi, both
# multiples of sin's own period). 

equations = ShallowWaterMomentEquations2D(gravity = 9.812, H0 = 0.0, n_moments = 4)

if !@isdefined(HE2_ALPHA1)
    const HE2_ALPHA1 = 1.0
end
if !@isdefined(HE2_ALPHA2)
    const HE2_ALPHA2 = 2.0
end
if !@isdefined(HE2_BETA)
    const HE2_BETA = 1.0
end
if !@isdefined(HE2_ZBAR)
    const HE2_ZBAR = 0.0
end

@inline H0_profile_xy(xi) = 1.0 + 0.3 * sin(xi)

@inline function zb_profile_xy(x1, x2, gravity)
    xi = HE2_ALPHA1 * x1 + HE2_ALPHA2 * x2
    H = H0_profile_xy(xi)
    correction = (HE2_ALPHA1^2 + HE2_ALPHA2^2) * HE2_BETA^2 /
                (2 * gravity * sin(HE2_BETA * H)^2)
    return HE2_ZBAR - H - correction
end

# Velocity profile at combined coordinate xi, rescaled depth xi_z in [0,1] (Eq. (4.5)/(4.6)),
# same cos(beta*H*xi_z) shape for both components, differing only by the alpha1/alpha2 prefactor
@inline function u_exact_profile_xy(x1, x2, xi_z, alpha_dir)
    xi = HE2_ALPHA1 * x1 + HE2_ALPHA2 * x2
    H = H0_profile_xy(xi)
    return (alpha_dir * HE2_BETA / sin(HE2_BETA * H)) * cos(HE2_BETA * H * xi_z)
end

# Same projection machinery as setup_hydrostatic_euler_2d.jl, reused directly for whichever
# velocity component (u or v) is passed in via alpha_dir
function project_moment_i_xy(x1, x2, i, alpha_dir, u_m)
    M = 10
    nodes, weights = gauss_nodes_weights(M)
    integral = 0.0
    for m in 1:M
        xiz = 0.5 * (nodes[m] + 1)
        phi_i, _ = shifted_legendre_polynomial_and_derivative(i, xiz)
        integral += (u_exact_profile_xy(x1, x2, xiz, alpha_dir) - u_m) * phi_i * weights[m] * 0.5
    end
    return (2 * i + 1) * integral
end

function initial_condition_hydrostatic_euler_xy_2d(x, t,
                                                   equations::Union{ShallowWaterMomentEquations2D,
                                                                    ShallowWaterLinearizedMomentEquations2D})
    x1, x2 = x[1], x[2]
    xi = HE2_ALPHA1 * x1 + HE2_ALPHA2 * x2
    H = H0_profile_xy(xi)   # depth, matching the paper's H0

    g = equations.gravity
    b = zb_profile_xy(x1, x2, g)
    eta = H + b   # prim2cons needs the total surface height, not the depth alone

    v1 = HE2_ALPHA1 / H   # depth-averaged u_m: same alpha/H simplification as the 2D case,
                         # now with alpha1 in place of the single alpha
    v2 = HE2_ALPHA2 / H   # depth-averaged v_m nonzero here, unlike
                         # setup_hydrostatic_euler_2d.jl

    a = zeros(equations.n_moments)   # alpha_i, projected from u's profile
    c = zeros(equations.n_moments)   # beta_i, projected from v's profile 
                                    # nonzero here (in fact exactly (alpha2/alpha1)*a, given
                                    # u and v share the same z-shape up to that prefactor)
    for i in 1:equations.n_moments
        a[i] = project_moment_i_xy(x1, x2, i, HE2_ALPHA1, v1)
        c[i] = project_moment_i_xy(x1, x2, i, HE2_ALPHA2, v2)
    end

    return prim2cons(SVector(eta, v1, v2, a..., c..., b), equations)
end

initial_condition = initial_condition_hydrostatic_euler_xy_2d

###############################################################################
# Get the DG approximation space: smooth stationary solution, no shock-capturing needed

volume_flux = (flux_ec, flux_nonconservative_ec)
surface_flux = (FluxPlusDissipation(flux_ec,
                                    DissipationLaxFriedrichsEntropyVariables(Trixi.max_abs_speed)),
                flux_nonconservative_ec)

basis = LobattoLegendreBasis(3)
solver = DGSEM(basis, surface_flux, VolumeIntegralFluxDifferencing(volume_flux))

###############################################################################
# Domain [0,2*pi] x [0,pi] 

coordinates_min = (0.0, 0.0)
coordinates_max = (Float64(2 * pi), Float64(2 * pi))


mesh = TreeMesh(coordinates_min,
                coordinates_max,
                initial_refinement_level = 4, # K=16 per direction
                periodicity = true)

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                    boundary_conditions = boundary_condition_periodic)