# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Struct used for multiple dispatch on boundary conditions that set the water height at the boundary.
struct BoundaryConditionWaterHeight{F <: Function}
    h_boundary::F
end

# Struct used for multiple dispatch on boundary conditions that set the momentum at the boundary.
struct BoundaryConditionMomentum{F <: Function}
    hv_boundary::F
end

# Number of variables that are constant in time but stored in the state vector, e.g., the
# bottom topography. These variables must be stored as the last entries of the state vector.
# The Lax-Friedrichs and HLL type numerical fluxes do not add dissipation to these variables, see
# `numerical_fluxes.jl`.
@inline nstaticvariables(::Trixi.AbstractEquations) = 0

# Set the variables that are constant in time to zero
@inline function zero_static_variables(u, equations)
    n_evolved = nvariables(equations) - nstaticvariables(equations)
    return SVector(ntuple(i -> i <= n_evolved ? u[i] : zero(eltype(u)),
                          Val(nvariables(equations))))
end

####################################################################################################
# Include files with actual implementations for different systems of equations.

include("shallow_water_quasi_1d.jl")

include("infiltration_models.jl")
include("shallow_water_1d.jl")
include("shallow_water_2d.jl")

include("sediment_closure_models.jl")
include("shallow_water_exner_1d.jl")
include("shallow_water_exner_2d.jl")

include("shallow_water_two_layer_1d.jl")
include("shallow_water_two_layer_2d.jl")

abstract type AbstractShallowWaterMultiLayerEquations{NDIMS, NVARS, NLAYERS} <:
              Trixi.AbstractEquations{NDIMS, NVARS} end
include("shallow_water_multilayer_1d.jl")
include("shallow_water_multilayer_2d.jl")

"""
    eachlayer(equations::AbstractShallowWaterMultiLayerEquations)

Return an iterator over the indices that specify the location in relevant data structures
for the layers in `AbstractShallowWaterMultiLayerEquations`.
"""
@inline function eachlayer(equations::AbstractShallowWaterMultiLayerEquations)
    Base.OneTo(nlayers(equations))
end

"""
    nlayers(equations::AbstractShallowWaterMultiLayerEquations)

Retrieve the number of layers from an equation instance of the `AbstractShallowWaterMultiLayerEquations`.
"""
@inline function nlayers(::AbstractShallowWaterMultiLayerEquations{NDIMS, NVARS,
                                                                   NLAYERS}) where {
                                                                                    NDIMS,
                                                                                    NVARS,
                                                                                    NLAYERS
                                                                                    }
    NLAYERS
end

abstract type AbstractMomentEquations{NDIMS, NVARS, NMOMENTS} <:
              Trixi.AbstractEquations{NDIMS, NVARS} end
# Include routines to compute the moment matrices
include("moment_matrices.jl")

include("shallow_water_linearized_moments_1d.jl")
include("shallow_water_linearized_moments_2d.jl")
include("shallow_water_moments_1d.jl")
include("shallow_water_moments_2d.jl")

"""
    eachmoment(equations::AbstractMomentEquations)

Return an iterator over the indices that specify the location in relevant data structures
for the moments in `AbstractMomentEquations`.
"""
@inline function eachmoment(equations::AbstractMomentEquations)
    Base.OneTo(nmoments(equations))
end

"""
    nmoments(equations::AbstractMomentEquations)

Retrieve the number of moments from an equation instance of the `AbstractMomentEquations`.
"""
@inline function nmoments(::AbstractMomentEquations{NDIMS, NVARS, NMOMENTS}) where {
                                                                                    NDIMS,
                                                                                    NVARS,
                                                                                    NMOMENTS
                                                                                    }
    NMOMENTS
end

include("hyperbolic_sainte_marie_1d.jl")

# Shallow water type equations, for which the Lax-Friedrichs and HLL type numerical fluxes are
# specialized in `numerical_fluxes.jl`. We dispatch on the abstract types to allow new equations
# to opt in by specializing `nstaticvariables`.
const AbstractShallowWaterTypeEquations = Union{Trixi.AbstractShallowWaterEquations,
                                                AbstractShallowWaterMultiLayerEquations,
                                                AbstractMomentEquations}

# TODO: Add suitable default thresholds for Float32
# Provide default thresholds dependent on number format (Currently default thresholds are only provided
# for Float64)
default_threshold_partially_wet(::Type{Float64}) = 1e-4
default_threshold_partially_wet(catchall) = throw(ArgumentError("threshold_partially_wet must be provided for non-Float64 types"))

default_threshold_desingularization(::Type{Float64}) = 1e-10
default_threshold_desingularization(catchall) = throw(ArgumentError("threshold_desingularization must be provided for non-Float64 types"))
end # @muladd
