module TestUnit

using Test
using Trixi
using TrixiShallowWater

include("test_trixi.jl")

# Start with a clean environment: remove TrixiShallowWater.jl output directory if it exists
outdir = "out"
isdir(outdir) && rm(outdir, recursive = true)

# Run various unit (= non-elixir-triggered) tests
@testset "Unit tests" begin
#! format: noindent

@timed_testset "Printing indicators/controllers" begin
    # Note: Constructing indicators/controllers using the parameters below doesn't make sense.
    # It's just useful to run basic tests of `show` methods.

    indicator_hg_swe = IndicatorHennemannGassnerShallowWater(1.0, 0.0, true, "variable",
                                                             "cache")
    @test_nowarn show(stdout, indicator_hg_swe)
end

@testset "Conversion between conservative / entropy variables" begin
    @timed_testset "ShallowWaterEquations" begin
        H, v1, v2, b = 3.5, 0.25, 0.1, 0.4

        let equations = ShallowWaterEquations1D(gravity = 9.8)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(H, v1, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            entropy_vars = cons2entropy(cons_vars, equations)
            @test cons_vars ≈ entropy2cons(entropy_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test total_energy ≈ entropy(cons_vars, equations)
            @test total_energy ≈
                  energy_internal(cons_vars, equations) +
                  energy_kinetic(cons_vars, equations)
            # test tuple args
            cons_vars = prim2cons((H, v1, b), equations)
            entropy_vars = cons2entropy(cons_vars, equations)
            @test cons_vars ≈ entropy2cons(entropy_vars, equations)
        end

        let equations = ShallowWaterEquations2D(gravity = 9.8)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(H, v1, v2, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            entropy_vars = cons2entropy(cons_vars, equations)
            @test cons_vars ≈ entropy2cons(entropy_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test total_energy ≈ entropy(cons_vars, equations)

            # test tuple args
            cons_vars = prim2cons((H, v1, v2, b), equations)
            entropy_vars = cons2entropy(cons_vars, equations)
            @test cons_vars ≈ entropy2cons(entropy_vars, equations)
        end
    end

    @timed_testset "ShallowWaterEquationsQuasi1D" begin
        H, v1, v2, b, a = 3.5, 0.25, 0.1, 0.4, 0.3
        let equations = ShallowWaterEquationsQuasi1D(gravity = 9.8)
            cons_vars = prim2cons(SVector(H, v1, b, a), equations)
            entropy_vars = cons2entropy(cons_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test entropy(cons_vars, equations) ≈ a * total_energy
        end
    end

    @timed_testset "ShallowWaterTwoLayerEquations" begin
        H_upper, v1_upper, v2_upper, H_lower, v1_lower, v2_lower, b = 3.5, 0.25, 0.13,
                                                                      2.5,
                                                                      0.1, 0.37, 0.4

        let equations = ShallowWaterTwoLayerEquations1D(gravity = 9.8,
                                                        rho_upper = 0.9,
                                                        rho_lower = 1.0)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(H_upper, v1_upper, H_lower, v1_lower, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test total_energy ≈ entropy(cons_vars, equations)
            @test total_energy ≈
                  energy_internal(cons_vars, equations) +
                  energy_kinetic(cons_vars, equations)
        end

        let equations = ShallowWaterTwoLayerEquations2D(gravity = 9.8,
                                                        rho_upper = 0.9,
                                                        rho_lower = 1.0)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(H_upper, v1_upper, v2_upper, H_lower, v1_lower,
                                v2_lower, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test total_energy ≈ entropy(cons_vars, equations)
            @test total_energy ≈
                  energy_internal(cons_vars, equations) +
                  energy_kinetic(cons_vars, equations)
        end
    end

    @timed_testset "ShallowWaterMultiLayerEquations" begin
        H = (3.5, 2.5, 1.5)
        v1 = (0.25, 0.1, 0.37)
        v2 = (0.13, 0.2, 0.3)
        b = 0.4

        let equations = ShallowWaterMultiLayerEquations1D(gravity = 9.8,
                                                          rhos = (0.7, 0.8, 0.9))
            # test conservion between primitive and conservative variables
            prim_vars = SVector(H..., v1..., b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test total_energy ≈ entropy(cons_vars, equations)
            @test total_energy ≈
                  energy_internal(cons_vars, equations) +
                  energy_kinetic(cons_vars, equations)
        end

        let equations = ShallowWaterMultiLayerEquations2D(gravity = 9.8,
                                                          rhos = (0.7, 0.8, 0.9))
            # test conservion between primitive and conservative variables
            prim_vars = SVector(H..., v1..., v2..., b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            total_energy = energy_total(cons_vars, equations)
            @test total_energy ≈ entropy(cons_vars, equations)
            @test total_energy ≈
                  energy_internal(cons_vars, equations) +
                  energy_kinetic(cons_vars, equations)
        end
    end

    @timed_testset "ShallowWaterExnerEquations" begin
        h, v, h_b = (1.0, 0.3, 0.1)

        let equations = ShallowWaterExnerEquations1D(gravity = 9.81, rho_f = 0.9,
                                                     rho_s = 1.0, porosity = 0.4,
                                                     sediment_model = GrassModel(A_g = 0.01))
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(h, v, h_b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]
        end

        h, v1, v2, h_b = (1.1, 0.3, -0.65, 0.126)

        let equations = ShallowWaterExnerEquations2D(gravity = 9.81, rho_f = 0.9,
                                                     rho_s = 1.0, porosity = 0.4,
                                                     sediment_model = GrassModel(A_g = 0.01))
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(h, v1, v2, h_b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]

            # Test flux consistencies
            @test Trixi.flux(cons_vars, 1, equations) ≈
                  flux_ersing_etal(cons_vars, cons_vars, 1, equations)
            @test Trixi.flux(cons_vars, 2, equations) ≈
                  flux_ersing_etal(cons_vars, cons_vars, 2, equations)

            normal_direction = SVector(0.01812947482438032, -0.20620930120920572)
            @test Trixi.flux(cons_vars, normal_direction, equations) ≈
                  flux_ersing_etal(cons_vars, cons_vars, normal_direction, equations)

            # Test consistency
            @test water_sediment_height(prim_vars, equations) ≈
                  equations.gravity * h * h_b
        end
    end

    @timed_testset "ShallowWaterMomentEquations" begin
        h, v, a1, a2, b = (1.0, 0.3, 0.15, 0.15, 0.1)

        let equations = ShallowWaterMomentEquations1D(gravity = 9.81, n_moments = 2)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(h, v, a1, a2, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]
        end

        let equations = ShallowWaterLinearizedMomentEquations1D(gravity = 9.81,
                                                                n_moments = 2)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(h, v, a1, a2, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]
        end
    end

    @timed_testset "ShallowWaterMomentEquations2D" begin
        # Primitive variables are ordered as (H, v1, v2, a_1, ..., a_n, c_1, ..., c_n, b)
        h, v1, v2, a1, a2, c1, c2, b = (1.0, 0.3, -0.2, 0.15, 0.1, -0.05, 0.12, 0.1)

        let equations = ShallowWaterMomentEquations2D(gravity = 9.81, n_moments = 2)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(h, v1, v2, a1, a2, c1, c2, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]
        end

        let equations = ShallowWaterLinearizedMomentEquations2D(gravity = 9.81,
                                                                n_moments = 2)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(h, v1, v2, a1, a2, c1, c2, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]
        end
    end

    @timed_testset "HyperbolicSainteMarieEquations" begin
        H, v, w, p, b = (1.0, 0.3, 0.15, 0.15, 0.1)

        let equations = HyperbolicSainteMarieEquations1D(gravity = 9.81, h_ref = 2.0,
                                                         alpha = 3.0)
            # Test conversion between primitive and conservative variables
            prim_vars = SVector(H, v, w, p, b)
            cons_vars = prim2cons(prim_vars, equations)
            @test prim_vars ≈ cons2prim(cons_vars, equations)

            # The total energy is the mathematical entropy
            @test energy_total(cons_vars, equations) ≈ entropy(cons_vars, equations)

            # Test conversion from conservative to entropy variables
            entropy_vars = cons2entropy(cons_vars, equations)
            @test entropy_vars[1:(end - 1)] ≈
                  Trixi.ForwardDiff.gradient(u -> entropy(u, equations), cons_vars)[1:(end - 1)]

            # Test flux consistencies
            alpha_coefficients = (1 / 2, 1.0, 2 / 3)
            surface_flux = FluxArtianoEtal(alpha_coefficients...)
            @test Trixi.flux(cons_vars, 1, equations) ≈
                  surface_flux(cons_vars, cons_vars, 1, equations)
        end
    end
end

@timed_testset "Consistency check for HLL flux (naive): SWE" begin
    flux_hll = FluxHLL(min_max_speed_naive)

    equations = ShallowWaterEquations1D(gravity = 9.81)
    u = SVector(1, 0.5, 0.0)
    @test flux_hll(u, u, 1, equations) ≈ flux(u, 1, equations)

    u_ll = SVector(0.1, 1.0, 0.0)
    u_rr = SVector(0.1, 1.0, 0.0)
    @test flux_hll(u_ll, u_rr, 1, equations) ≈ flux(u_ll, 1, equations)

    u_ll = SVector(0.1, -1.0, 0.0)
    u_rr = SVector(0.1, -1.0, 0.0)
    @test flux_hll(u_ll, u_rr, 1, equations) ≈ flux(u_rr, 1, equations)

    equations = ShallowWaterEquations2D(gravity = 9.81)
    normal_directions = [SVector(1.0, 0.0),
        SVector(0.0, 1.0),
        SVector(0.5, -0.5),
        SVector(-1.2, 0.3)]
    u = SVector(1, 0.5, 0.5, 0.0)
    for normal_direction in normal_directions
        @test flux_hll(u, u, normal_direction, equations) ≈
              flux(u, normal_direction, equations)
    end

    normal_direction = SVector(1.0, 0.0, 0.0)
    u_ll = SVector(0.1, 1.0, 1.0, 0.0)
    u_rr = SVector(0.1, 1.0, 1.0, 0.0)
    @test flux_hll(u_ll, u_rr, normal_direction, equations) ≈
          flux(u_ll, normal_direction, equations)

    u_ll = SVector(0.1, -1.0, -1.0, 0.0)
    u_rr = SVector(0.1, -1.0, -1.0, 0.0)
    @test flux_hll(u_ll, u_rr, normal_direction, equations) ≈
          flux(u_rr, normal_direction, equations)
end

@timed_testset "Consistency check for HLL flux with Davis wave speed estimates: SWE" begin
    flux_hll = FluxHLL(min_max_speed_davis)

    equations = ShallowWaterEquations1D(gravity = 9.81)
    u = SVector(1, 0.5, 0.0)
    @test flux_hll(u, u, 1, equations) ≈ flux(u, 1, equations)

    equations = ShallowWaterEquations2D(gravity = 9.81)
    normal_directions = [SVector(1.0, 0.0),
        SVector(0.0, 1.0),
        SVector(0.5, -0.5),
        SVector(-1.2, 0.3)]
    u = SVector(1, 0.5, 0.5, 0.0)
    for normal_direction in normal_directions
        @test flux_hll(u, u, normal_direction, equations) ≈
              flux(u, normal_direction, equations)
    end

    orientations = [1, 2]
    for orientation in orientations
        @test flux_hll(u, u, orientation, equations) ≈ flux(u, orientation, equations)
    end
end

@timed_testset "Consistency check for HLLE flux: SWE" begin
    equations = ShallowWaterEquations1D(gravity = 9.81)
    u = SVector(1, 0.5, 0.0)
    @test flux_hlle(u, u, 1, equations) ≈ flux(u, 1, equations)

    equations = ShallowWaterEquations2D(gravity = 9.81)
    normal_directions = [SVector(1.0, 0.0),
        SVector(0.0, 1.0),
        SVector(0.5, -0.5),
        SVector(-1.2, 0.3)]
    orientations = [1, 2]

    u = SVector(1, 0.5, 0.5, 0.0)

    for orientation in orientations
        @test flux_hlle(u, u, orientation, equations) ≈ flux(u, orientation, equations)
    end

    for normal_direction in normal_directions
        @test flux_hlle(u, u, normal_direction, equations) ≈
              flux(u, normal_direction, equations)
    end
end

@timed_testset "Consistency check for entropy conservative fluxes with normal direction: SWE 1D" begin
    equations = ShallowWaterEquations1D(gravity = 9.81)
    normal_directions = [SVector(1.0),
        SVector(-1.0),
        SVector(0.5),
        SVector(-1.2)]

    u = prim2cons(SVector(3.5, 0.25, 0.4), equations)
    u_ll = prim2cons(SVector(3.5, 0.25, 0.4), equations)
    u_rr = prim2cons(SVector(2.5, -0.1, 0.3), equations)

    for normal_direction in normal_directions
        # Consistency with the physical flux in the normal direction
        @test flux_wintermeyer_etal(u, u, normal_direction, equations) ≈
              flux(u, normal_direction, equations)
        @test flux_fjordholm_etal(u, u, normal_direction, equations) ≈
              flux(u, normal_direction, equations)
        # The 1D flux in normal direction is the orientation flux scaled by the normal
        @test flux_wintermeyer_etal(u_ll, u_rr, normal_direction, equations) ≈
              normal_direction[1] * flux_wintermeyer_etal(u_ll, u_rr, 1, equations)
        @test flux_fjordholm_etal(u_ll, u_rr, normal_direction, equations) ≈
              normal_direction[1] * flux_fjordholm_etal(u_ll, u_rr, 1, equations)
        @test flux_nonconservative_wintermeyer_etal(u_ll, u_rr, normal_direction,
                                                    equations) ≈
              normal_direction[1] *
              flux_nonconservative_wintermeyer_etal(u_ll, u_rr, 1, equations)
        @test flux_nonconservative_fjordholm_etal(u_ll, u_rr, normal_direction,
                                                  equations) ≈
              normal_direction[1] *
              flux_nonconservative_fjordholm_etal(u_ll, u_rr, 1, equations)
    end
end

@testset "Velocity functions for different equations" begin
    v1, v2 = pi, exp(1.0) # use pi, exp to test with non-trivial numbers
    v_vector = SVector(v1, v2)
    normal_direction_2d = SVector(pi^2, pi^3)
    v_normal_1d = v1 * normal_direction_2d[1]
    v_normal_2d = v1 * normal_direction_2d[1] + v2 * normal_direction_2d[2]
    H, b = exp(pi), exp(pi^2)
    gravity, H0 = 9.91, 0.1 # Standard numbers + 0.1

    shallow_water_1d = ShallowWaterEquations1D(; gravity, H0)
    u = prim2cons(SVector(H, v1, b), shallow_water_1d)
    @test isapprox(velocity(u, shallow_water_1d), v1)

    shallow_water_2d = ShallowWaterEquations2D(; gravity, H0)
    u = prim2cons(SVector(H, v1, v2, b), shallow_water_2d)
    @test isapprox(velocity(u, shallow_water_2d), SVector(v1, v2))
    @test isapprox(velocity(u, normal_direction_2d, shallow_water_2d), v_normal_2d)
    for orientation in 1:2
        @test isapprox(velocity(u, orientation, shallow_water_2d),
                       v_vector[orientation])
    end

    hyperbolic_sainte_marie = HyperbolicSainteMarieEquations1D(; gravity)
    p = 10.0
    u = prim2cons(SVector(H, v1, v2, p, b), hyperbolic_sainte_marie)
    @test isapprox(velocity(u, hyperbolic_sainte_marie), v1)
end

@timed_testset "Exception check Cardano's formula" begin
    error_message = "DomainError with Negative discriminant in Cardano's formula. Would give complex roots."

    let equations = ShallowWaterExnerEquations1D(gravity = 9.81, rho_f = 0.9,
                                                 rho_s = 1.0, porosity = 0.4,
                                                 sediment_model = GrassModel(A_g = 0.01))
        u = SVector(-1.1, 4.5, 1.2)
        @test_throws error_message TrixiShallowWater.eigvals_cardano(u, 1, equations)
    end

    let equations = ShallowWaterExnerEquations2D(gravity = 9.81, rho_f = 0.9,
                                                 rho_s = 1.0, porosity = 0.4,
                                                 sediment_model = GrassModel(A_g = 0.01))
        u = SVector(-1.1, 4.5, -3.5, 1.2)
        normal_direction = SVector(0.01812947482438032, -0.20620930120920572)
        @test_throws error_message TrixiShallowWater.eigvals_cardano(u, 1, equations)
        @test_throws error_message TrixiShallowWater.eigvals_cardano(u,
                                                                     normal_direction,
                                                                     equations)
    end
end

@timed_testset "SWE-Exner eigenvalue / eigenvector computation" begin
    h, v, h_b = (1.0, 0.3, 0.1)

    let equations = ShallowWaterExnerEquations1D(gravity = 9.81, rho_f = 0.9,
                                                 rho_s = 1.0, porosity = 0.4,
                                                 sediment_model = GrassModel(A_g = 0.01))
        u = SVector(h, h * v, h_b)
        r = equations.r
        g = equations.gravity

        # Compute effective sediment height
        h_s = TrixiShallowWater.effective_sediment_height(SVector(h, h * v, 0.0),
                                                          equations)
        dq_s_dh, dq_s_dhv, _ = Trixi.ForwardDiff.gradient(u -> TrixiShallowWater.sediment_discharge(u,
                                                                                                    equations),
                                                          u)

        # flux Jacobian
        A = [0 1 0; (g * (h + h_s)-v^2) (2*v) (g*(h + 1 / equations.r * h_s));
             dq_s_dh dq_s_dhv 0]

        # Compute the eigenvalues using Cardano's formula
        λ1, λ2, λ3 = TrixiShallowWater.eigvals_cardano(SVector(h, h * v, h_b), 1,
                                                       equations)

        # Precompute some common expressions
        c1 = g * (h + h_s)
        c2 = g * (h + h_s / r)

        # Eigenvector matrix
        r31 = ((v - λ1)^2 - c1) / c2
        r32 = ((v - λ2)^2 - c1) / c2
        r33 = ((v - λ3)^2 - c1) / c2
        R = [[1 1 1]; [λ1 λ2 λ3]; [r31 r32 r33]]

        # Inverse eigenvector matrix
        d1 = (λ1 - λ2) * (λ1 - λ3)
        d2 = (λ2 - λ1) * (λ2 - λ3)
        d3 = (λ3 - λ2) * (λ3 - λ1)
        R_inv = [(c1 - v^2 + λ2 * λ3)/d1 (2 * v - λ2 - λ3)/d1 c2/d1;
                 (c1 - v^2 + λ1 * λ3)/d2 (2 * v - λ1 - λ3)/d2 c2/d2;
                 (c1 - v^2 + λ1 * λ2)/d3 (2 * v - λ2 - λ1)/d3 c2/d3]

        # Eigenvalue vale matrix
        Λ = [λ1 0 0; 0 λ2 0; 0 0 λ3]

        @test R * R_inv ≈ [1 0 0; 0 1 0; 0 0 1]
        @test A ≈ R * Λ * R_inv
    end

    h, v1, v2, h_b = (1.1, 0.3, -0.65, 0.126)

    let equations = ShallowWaterExnerEquations2D(gravity = 9.81, rho_f = 0.9,
                                                 rho_s = 1.0, porosity = 0.4,
                                                 sediment_model = GrassModel(A_g = 0.01))
        u = SVector(h, h * v1, h * v2, h_b)
        r = equations.r
        g = equations.gravity

        # Check in the x-direction

        # Compute effective sediment height and discharge
        h_s = TrixiShallowWater.effective_sediment_height(u, equations)
        dq_s1_dh, dq_s1_dhv1, dq_s1_dhv2, _ = Trixi.ForwardDiff.gradient(u -> TrixiShallowWater.sediment_discharge(u,
                                                                                                                   equations)[1],
                                                                         u)

        # flux Jacobian
        A = [0 1 0 0; (g * (h + h_s)-v1^2) (2*v1) 0 (g*(h + h_s / r)); -v1*v2 v2 v1 0;
             dq_s1_dh dq_s1_dhv1 dq_s1_dhv2 0]

        # Compute the eigenvalues using Cardano's formula
        λ1, λ2, λ3, λ4 = TrixiShallowWater.eigvals_cardano(u, 1, equations)

        # Precompute some common expressions
        c1 = g * (h + h_s)
        c2 = g * (h + h_s / r)

        # Eigenvector matrix
        r34 = -(dq_s1_dh + λ4 * (dq_s1_dhv1 + c1 / c2)) / dq_s1_dhv2
        r41 = ((v1 - λ1)^2 - c1) / c2
        r42 = ((v1 - λ2)^2 - c1) / c2
        r43 = ((v1 - λ3)^2 - c1) / c2
        R = [[1 1 1 1]; [λ1 λ2 λ3 λ4]; [v2 v2 v2 r34]; [r41 r42 r43 -c1 / c2]]

        # Inverse eigenvector matrix
        d1 = (λ1 - λ2) * (λ1 - λ3)
        d2 = (λ2 - λ1) * (λ2 - λ3)
        d3 = (λ3 - λ2) * (λ3 - λ1)
        D = r34 - v2
        r_inv11 = (v2 * dq_s1_dhv2 * (v1 - λ2) * (v1 - λ3) +
                   (v1^2 - λ2 * λ3 - c1) *
                   (v2 * dq_s1_dhv2 + dq_s1_dh + (dq_s1_dhv1 + c1 / c2) * v1)) /
                  (D * d1 * dq_s1_dhv2)
        r_inv21 = (v2 * dq_s1_dhv2 * (v1 - λ1) * (v1 - λ3) +
                   (v1^2 - λ1 * λ3 - c1) *
                   (v2 * dq_s1_dhv2 + dq_s1_dh + (dq_s1_dhv1 + c1 / c2) * v1)) /
                  (D * d2 * dq_s1_dhv2)
        r_inv31 = (v2 * dq_s1_dhv2 * (v1 - λ1) * (v1 - λ2) +
                   (v1^2 - λ1 * λ2 - c1) *
                   (v2 * dq_s1_dhv2 + dq_s1_dh + (dq_s1_dhv1 + c1 / c2) * v1)) /
                  (D * d3 * dq_s1_dhv2)
        R_inv = [r_inv11 (2 * v1 - λ2 - λ3)/d1 -(v1 - λ2) * (v1 - λ3)/(D * d1) c2/d1;
                 r_inv21 (2 * v1 - λ1 - λ3)/d2 -(v1 - λ1) * (v1 - λ3)/(D * d2) c2/d2;
                 r_inv31 (2 * v1 - λ2 - λ1)/d3 -(v1 - λ1) * (v1 - λ2)/(D * d3) c2/d3;
                 -v2/D 0 1/D 0]

        # Eigenvalue vale matrix
        Λ = [λ1 0 0 0; 0 λ2 0 0; 0 0 λ3 0; 0 0 0 λ4]

        @test R * R_inv ≈ [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]
        @test A ≈ R * Λ * R_inv

        # Check in the y-direction

        # Compute effective sediment discharge
        dq_s2_dh, dq_s2_dhv1, dq_s2_dhv2, _ = Trixi.ForwardDiff.gradient(u -> TrixiShallowWater.sediment_discharge(u,
                                                                                                                   equations)[2],
                                                                         u)

        # flux Jacobian
        A = [0 0 1 0; -v1*v2 v2 v1 0; (g * (h + h_s)-v2^2) 0 (2*v2) (g*(h + h_s / r));
             dq_s2_dh dq_s2_dhv1 dq_s2_dhv2 0]

        # Compute the eigenvalues using Cardano's formula
        λ1, λ2, λ3, λ4 = TrixiShallowWater.eigvals_cardano(u, 2, equations)

        # Precompute some common expressions
        c1 = g * (h + h_s)
        c2 = g * (h + h_s / r)

        # Eigenvector matrix
        r24 = -(dq_s2_dh + λ4 * (dq_s2_dhv2 + c1 / c2)) / dq_s2_dhv1
        r41 = ((v2 - λ1)^2 - c1) / c2
        r42 = ((v2 - λ2)^2 - c1) / c2
        r43 = ((v2 - λ3)^2 - c1) / c2
        R = [[1 1 1 1]; [v1 v1 v1 r24]; [λ1 λ2 λ3 λ4]; [r41 r42 r43 -c1 / c2]]

        # Inverse eigenvector matrix
        d1 = (λ1 - λ2) * (λ1 - λ3)
        d2 = (λ2 - λ1) * (λ2 - λ3)
        d3 = (λ3 - λ2) * (λ3 - λ1)
        D = r24 - v1
        r_inv11 = (v1 * dq_s2_dhv1 * (v2 - λ2) * (v2 - λ3) +
                   (v2^2 - λ2 * λ3 - c1) *
                   (v1 * dq_s2_dhv1 + dq_s2_dh + (dq_s2_dhv2 + c1 / c2) * v2)) /
                  (D * d1 * dq_s2_dhv1)
        r_inv21 = (v1 * dq_s2_dhv1 * (v2 - λ1) * (v2 - λ3) +
                   (v2^2 - λ1 * λ3 - c1) *
                   (v1 * dq_s2_dhv1 + dq_s2_dh + (dq_s2_dhv2 + c1 / c2) * v2)) /
                  (D * d2 * dq_s2_dhv1)
        r_inv31 = (v1 * dq_s2_dhv1 * (v2 - λ1) * (v2 - λ2) +
                   (v2^2 - λ1 * λ2 - c1) *
                   (v1 * dq_s2_dhv1 + dq_s2_dh + (dq_s2_dhv2 + c1 / c2) * v2)) /
                  (D * d3 * dq_s2_dhv1)
        R_inv = [r_inv11 -(v2 - λ2) * (v2 - λ3)/(D * d1) (2 * v2 - λ2 - λ3)/d1 c2/d1;
                 r_inv21 -(v2 - λ1) * (v2 - λ3)/(D * d2) (2 * v2 - λ1 - λ3)/d2 c2/d2;
                 r_inv31 -(v2 - λ1) * (v2 - λ2)/(D * d3) (2 * v2 - λ2 - λ1)/d3 c2/d3;
                 -v1/D 1/D 0 0]

        # Eigenvalue vale matrix
        Λ = [λ1 0 0 0; 0 λ2 0 0; 0 0 λ3 0; 0 0 0 λ4]

        @test R * R_inv ≈ [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]
        @test A ≈ R * Λ * R_inv

        # Check in the normal direction

        normal_direction = SVector(0.01812947482438032, -0.20620930120920572)

        norm_ = Trixi.norm(normal_direction)
        normal = normal_direction / norm_
        n1, n2 = normal

        # Get the velocities
        v1, v2 = TrixiShallowWater.velocity(u, equations)
        vn = n1 * v1 + n2 * v2
        vt = -n2 * v1 + n1 * v2

        # Compute the effective sediment height at the averaged solution state
        h_s = TrixiShallowWater.effective_sediment_height(u, equations)

        # Compute gradients of q_s1 and q_s2 using automatic differentiation.
        # Introduces a closure to make them a function of u only. This is necessary since the
        # gradient function only accepts functions of one variable.
        dq_s1_dh, dq_s1_dhv1, dq_s1_dhv2, _ = Trixi.ForwardDiff.gradient(u -> TrixiShallowWater.sediment_discharge(u,
                                                                                                                   equations)[1],
                                                                         u)
        dq_s2_dh, dq_s2_dhv1, dq_s2_dhv2, _ = Trixi.ForwardDiff.gradient(u -> TrixiShallowWater.sediment_discharge(u,
                                                                                                                   equations)[2],
                                                                         u)

        # Compute the normal gradients
        dq_sn_dh = n1 * dq_s1_dh + n2 * dq_s2_dh
        dq_sn_dhv1 = n1 * dq_s1_dhv1 + n2 * dq_s2_dhv1
        dq_sn_dhv2 = n1 * dq_s1_dhv2 + n2 * dq_s2_dhv2

        # flux Jacobian
        A = [[0 n1 n2 0];
             [(g * n1 * (h + h_s) - v1 * vn) (vn + n1 * v1) (n2 * v1) (g * n1 *
                                                                       (h + h_s / r))]
             [(g * n2 * (h + h_s) - v2 * vn) (n1 * v2) (vn + n2 * v2) (g * n2 *
                                                                       (h + h_s / r))]
             [dq_sn_dh dq_sn_dhv1 dq_sn_dhv2 0]]

        # Compute the nontrivial eigenvalues using Cardano's formula
        # The known eigenvalue of `vn` associated with the contact wave is returned last.
        λ1, λ2, λ3, λ4 = TrixiShallowWater.eigvals_cardano(u, normal_direction,
                                                           equations)

        # Precompute some common expressions
        c1 = g * (h + h_s)
        c2 = g * (h + h_s / r)
        kappa = (dq_sn_dh + vn * (n1 * dq_sn_dhv1 + n2 * dq_sn_dhv2 + c1 / c2)) /
                (n1 * dq_sn_dhv2 - n2 * dq_sn_dhv1)

        # Eigenvector matrix
        r41 = ((vn - λ1)^2 - c1) / c2
        r42 = ((vn - λ2)^2 - c1) / c2
        r43 = ((vn - λ3)^2 - c1) / c2

        # Build the right eigenvector matrix and its inverse in the normal direction
        R = [[1 1 1 1];
             [(λ1 * n1 - n2 * vt) (λ2 * n1 - n2 * vt) (λ3 * n1 - n2 * vt) (n1 * vn +
                                                                           n2 * kappa)]
             [(λ1 * n2 + n1 * vt) (λ2 * n2 + n1 * vt) (λ3 * n2 + n1 * vt) (n2 * vn -
                                                                           n1 * kappa)]
             [r41 r42 r43 -c1 / c2]]

        # Inverse eigenvector matrix
        d1 = (λ1 - λ2) * (λ1 - λ3)
        d2 = (λ2 - λ1) * (λ2 - λ3)
        d3 = (λ3 - λ2) * (λ3 - λ1)

        D = vt + kappa

        # first column
        r_inv11 = -(vt * (vn - λ2) * (vn - λ3) + D * (vn^2 - λ2 * λ3 - c1)) / (d1 * D)
        r_inv21 = -(vt * (vn - λ1) * (vn - λ3) + D * (vn^2 - λ1 * λ3 - c1)) / (d2 * D)
        r_inv31 = -(vt * (vn - λ1) * (vn - λ2) + D * (vn^2 - λ1 * λ2 - c1)) / (d3 * D)

        # second column
        r_inv12 = (-n2 * (vn - λ2) * (vn - λ3) + n1 * D * (2 * vn - λ2 - λ3)) / (d1 * D)
        r_inv22 = (-n2 * (vn - λ1) * (vn - λ3) + n1 * D * (2 * vn - λ1 - λ3)) / (d2 * D)
        r_inv32 = (-n2 * (vn - λ1) * (vn - λ2) + n1 * D * (2 * vn - λ2 - λ1)) / (d3 * D)

        # third column
        r_inv13 = (n1 * (vn - λ2) * (vn - λ3) + n2 * D * (2 * vn - λ2 - λ3)) / (d1 * D)
        r_inv23 = (n1 * (vn - λ1) * (vn - λ3) + n2 * D * (2 * vn - λ1 - λ3)) / (d2 * D)
        r_inv33 = (n1 * (vn - λ1) * (vn - λ2) + n2 * D * (2 * vn - λ2 - λ1)) / (d3 * D)

        R_inv = [r_inv11 r_inv12 r_inv13 c2/d1;
                 r_inv21 r_inv22 r_inv23 c2/d2;
                 r_inv31 r_inv32 r_inv33 c2/d3;
                 vt/D n2/D -n1/D 0]

        # Eigenvalue value matrix
        Λ = [λ1 0 0 0; 0 λ2 0 0; 0 0 λ3 0; 0 0 0 λ4]

        @test R * R_inv ≈ [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]
        @test A ≈ R * Λ * R_inv
    end
end

@timed_testset "Consistency check for waterheight_pressure" begin
    H, v1, v2, b = 3.5, 0.25, 0.1, 0.4

    let equations = ShallowWaterEquations1D(gravity = 9.8)
        cons_vars = prim2cons(SVector(H, v1, b), equations)
        @test waterheight_pressure(cons_vars, equations) ≈
              waterheight(cons_vars, equations) * pressure(cons_vars, equations)
    end

    let equations = ShallowWaterEquations2D(gravity = 9.8)
        cons_vars = prim2cons(SVector(H, v1, v2, b), equations)
        @test waterheight_pressure(cons_vars, equations) ≈
              waterheight(cons_vars, equations) * pressure(cons_vars, equations)
    end
end

@timed_testset "Constructor for rain/infiltration source term" begin
    let equations = ShallowWaterEquations1D(gravity = 9.81)
        precipitation_rate = 0.1
        infiltration_model = HortonModel(0.2, 0.1, 0.1)
        ref_source_term = SourceTermsRain((x, t) -> 0.1, infiltration_model)
        x = 0.3
        t = 0.2
        u = SVector(1.0, 0.5, 0.1)

        @test SourceTermsRain(0.1, infiltration_model, equations)(u, x, t, equations) ≈
              ref_source_term(u, x, t, equations)
        @test SourceTermsRain((x, t) -> 0.1, infiltration_model, equations)(u, x, t,
                                                                            equations) ≈
              ref_source_term(u, x, t, equations)
        @test_throws ArgumentError SourceTermsRain((x, t) -> 0.1f0, infiltration_model,
                                                   equations)(u, x, t,
                                                              equations)≈ref_source_term(u,
                                                                                         x,
                                                                                         t,
                                                                                         equations)
    end
end

@testset "Equivalent Wave Speed Estimates: max_abs_speed(naive)" begin
    @timed_testset "ShallowWaterEquations1D" begin
        equations = ShallowWaterEquations1D(gravity = 9.81)

        h_ll_rr = SVector(12.0, 12.0)
        hv_ll_rr = SVector(42.0, 24.0)
        b_ll_rr = SVector(pi, pi)

        u_ll = SVector(h_ll_rr[1], hv_ll_rr[1], b_ll_rr[1])
        u_rr = SVector(h_ll_rr[2], hv_ll_rr[2], b_ll_rr[2])

        @test max_abs_speed_naive(u_ll, u_rr, 1, equations) ≈
              max_abs_speed(u_ll, u_rr, 1, equations)
    end

    @timed_testset "ShallowWaterEquations2D" begin
        equations = ShallowWaterEquations2D(gravity = 9.81)

        h_ll_rr = SVector(12.0, 12.0)
        hv1_ll_rr = SVector(42.0, 24.0)
        hv2_ll_rr = SVector(24.0, 42.0)
        b_ll_rr = SVector(pi, pi)

        u_ll = SVector(h_ll_rr[1], hv1_ll_rr[1], hv2_ll_rr[1], b_ll_rr[1])
        u_rr = SVector(h_ll_rr[2], hv1_ll_rr[2], hv2_ll_rr[2], b_ll_rr[2])

        for orientation in [1, 2]
            @test max_abs_speed_naive(u_ll, u_rr, orientation, equations) ≈
                  max_abs_speed(u_ll, u_rr, orientation, equations)
        end

        normal_directions = [SVector(1.0, 0.0),
            SVector(0.0, 1.0),
            SVector(0.5, -0.5),
            SVector(-1.2, 0.3)]

        for normal_direction in normal_directions
            @test max_abs_speed_naive(u_ll, u_rr, normal_direction, equations) ≈
                  max_abs_speed(u_ll, u_rr, normal_direction, equations)
        end
    end

    @timed_testset "ShallowWaterEquationsQuasi1D" begin
        equations = ShallowWaterEquationsQuasi1D(gravity = 9.81)

        ah_ll_rr = SVector(12.0, 12.0)
        ahv_ll_rr = SVector(42.0, 24.0)
        b_ll_rr = SVector(pi, pi)
        a_ll_rr = SVector(0.1, 0.1)

        u_ll = SVector(ah_ll_rr[1], ahv_ll_rr[1], b_ll_rr[1], a_ll_rr[1])
        u_rr = SVector(ah_ll_rr[2], ahv_ll_rr[2], b_ll_rr[2], a_ll_rr[2])

        @test max_abs_speed_naive(u_ll, u_rr, 1, equations) ≈
              max_abs_speed(u_ll, u_rr, 1, equations)
    end

    @timed_testset "ShallowWaterMultiLayerEquations1D" begin
        equations = ShallowWaterMultiLayerEquations1D(gravity = 9.81,
                                                      rhos = (1.0, 4.2))

        u_ll = SVector(1.0, 0.5, 0.6, 0.8)
        u_rr = SVector(1.0, 0.5, 0.3, 0.4)

        @test max_abs_speed_naive(u_ll, u_rr, 1, equations) ≈
              max_abs_speed(u_ll, u_rr, 1, equations)
    end

    @timed_testset "ShallowWaterMultiLayerEquations2D" begin
        equations = ShallowWaterMultiLayerEquations2D(gravity = 9.81,
                                                      rhos = (0.8, 1.2))

        u_ll = SVector(1.0, 1.0, 0.6, 0.6, 0.8, 0.8)
        u_rr = SVector(1.0, 1.0, 0.3, 0.3, 0.4, 0.4)

        for orientation in [1, 2]
            @test max_abs_speed_naive(u_ll, u_rr, orientation, equations) ≈
                  max_abs_speed(u_ll, u_rr, orientation, equations)
        end

        normal_directions = [SVector(1.0, 0.0),
            SVector(0.0, 1.0),
            SVector(0.5, -0.5),
            SVector(-1.2, 0.3)]

        for normal_direction in normal_directions
            @test max_abs_speed_naive(u_ll, u_rr, normal_direction, equations) ≈
                  max_abs_speed(u_ll, u_rr, normal_direction, equations)
        end
    end

    @timed_testset "ShallowWaterTwoLayerEquations1D" begin
        equations = ShallowWaterTwoLayerEquations1D(gravity = 9.8,
                                                    rho_upper = 0.9, rho_lower = 1.0)

        u_ll = SVector(1.0, 0.5, 0.6, 0.8, 42)
        u_rr = SVector(1.0, 0.3, 0.6, 0.4, 42)

        @test max_abs_speed_naive(u_ll, u_rr, 1, equations) ≈
              max_abs_speed(u_ll, u_rr, 1, equations)
    end

    @timed_testset "ShallowWaterTwoLayerEquations2D" begin
        equations = ShallowWaterTwoLayerEquations2D(gravity = 9.81,
                                                    rho_upper = 0.9, rho_lower = 1.0)

        u_ll = SVector(1.0, 1.0, 0.6, 0.6, 0.8, 0.8, 42)
        u_rr = SVector(1.0, 0.5, 0.3, 0.6, 0.4, 0.4, 42)

        for orientation in [1, 2]
            @test max_abs_speed_naive(u_ll, u_rr, orientation, equations) ≈
                  max_abs_speed(u_ll, u_rr, orientation, equations)
        end

        normal_directions = [SVector(1.0, 0.0),
            SVector(0.0, 1.0),
            SVector(0.5, -0.5),
            SVector(-1.2, 0.3)]

        for normal_direction in normal_directions
            @test max_abs_speed_naive(u_ll, u_rr, normal_direction, equations) ≈
                  max_abs_speed(u_ll, u_rr, normal_direction, equations)
        end
    end
end # Equivalent Wave Speed Estimates: max_abs_speed(naive)

@timed_testset "Exception check for the 2LSWE" begin
    error_message = "Invalid input: Densities must be chosen such that rho_upper < rho_lower"
    @test_throws error_message ShallowWaterTwoLayerEquations1D(gravity = 9.81,
                                                               rho_upper = 1.0,
                                                               rho_lower = 0.9)
    @test_throws error_message ShallowWaterTwoLayerEquations2D(gravity = 9.81,
                                                               rho_upper = 1.0,
                                                               rho_lower = 0.9)
end

@timed_testset "Input argument check for the ML-SWE" begin
    @test_throws ArgumentError ShallowWaterMultiLayerEquations1D(gravity = 9.81,
                                                                 rhos = [
                                                                     -1.0,
                                                                     0.1,
                                                                     0.2
                                                                 ])
    @test_throws ArgumentError ShallowWaterMultiLayerEquations2D(gravity = 9.81,
                                                                 rhos = [
                                                                     -1.0,
                                                                     0.1,
                                                                     0.2
                                                                 ])
    @test_throws ArgumentError ShallowWaterMultiLayerEquations1D(gravity = 9.81,
                                                                 rhos = [0.1, 0.3, 0.2])
    @test_throws ArgumentError ShallowWaterMultiLayerEquations2D(gravity = 9.81,
                                                                 rhos = [0.1, 0.3, 0.2])
    # Ensure that both tuple and array input are equivalent
    @test ShallowWaterMultiLayerEquations1D(gravity = 9.81,
                                            rhos = [0.1, 0.2, 0.3]) ==
          ShallowWaterMultiLayerEquations1D(gravity = 9.81,
                                            rhos = (0.1, 0.2, 0.3))
    @test ShallowWaterMultiLayerEquations2D(gravity = 9.81,
                                            rhos = [0.1, 0.2, 0.3]) ==
          ShallowWaterMultiLayerEquations2D(gravity = 9.81,
                                            rhos = (0.1, 0.2, 0.3))

    # Check for argument error if initial condition is called with wrong number of layers
    equations = ShallowWaterMultiLayerEquations1D(gravity = 9.81,
                                                  rhos = (0.1, 0.2, 0.3, 0.4))
    @test_throws ArgumentError initial_condition_convergence_test(0.0, 0.0, equations)
    equations = ShallowWaterMultiLayerEquations2D(gravity = 9.81,
                                                  rhos = (0.1, 0.2, 0.3, 0.4))
    @test_throws ArgumentError initial_condition_convergence_test(0.0, 0.0, equations)
end

@timed_testset "Input argument check for SWE-Exner" begin
    # Type tests for GrassModel
    @test typeof(GrassModel(A_g = 0.1)) === typeof(GrassModel(A_g = 0.1, m_g = 3)) ===
          GrassModel{Float64}
    @test typeof(GrassModel(A_g = 0.1f0)) ===
          typeof(GrassModel(A_g = 0.1f0, m_g = 3)) === GrassModel{Float32}

    # Type tests for MeyerPeterMueller
    @test typeof(MeyerPeterMueller(theta_c = 0, d_s = 1e-3)) ===
          ShieldsStressModel{Float64}
    @test typeof(MeyerPeterMueller(theta_c = 0, d_s = 1.0f-3)) ===
          ShieldsStressModel{Float32}

    # Type tests for general ShieldsStressModel
    @test typeof(ShieldsStressModel(0.0, 1.5, 0.0, 8.0, 1.0, 0.0, 0.0, 1e-3)) ===
          ShieldsStressModel{Float64}
    @test typeof(ShieldsStressModel(0.0f0, 1.5f0, 0.0f0, 8.0f0, 1.0f0, 0.0f0, 0.0f0,
                                    1.0f-3)) === ShieldsStressModel{Float32}
    @test_throws MethodError ShieldsStressModel(0, 1.5, 0, 8, 1, 0, 0, 1e-3)
end

@timed_testset "Exception check for default_threshold functions" begin
    @test_throws ArgumentError TrixiShallowWater.default_threshold_partially_wet(Int64)
    @test_throws ArgumentError TrixiShallowWater.default_threshold_desingularization(Int64)
end

@timed_testset "Consistency check for boundary condition arguments" begin
    let
        equations = ShallowWaterEquations2D(gravity = 9.81)
        u_inner = SVector(1.0, 0.3, 0.3, 0.1)
        t = 1.0
        RealT = typeof(equations.gravity)

        # Check that the boundary condition functions have the correct output type
        boundary_condition = BoundaryConditionWaterHeight(1.0, equations)
        @test typeof(boundary_condition.h_boundary(t)) == RealT
        @test BoundaryConditionWaterHeight(t -> 1.0, equations).h_boundary(t) ==
              boundary_condition.h_boundary(t)
        @test BoundaryConditionWaterHeight(1, equations).h_boundary(t) ==
              boundary_condition.h_boundary(t)
        @test BoundaryConditionWaterHeight(1.0f0, equations).h_boundary(t) ==
              boundary_condition.h_boundary(t)

        @test_throws ArgumentError BoundaryConditionWaterHeight(t -> 1, equations)

        boundary_condition = BoundaryConditionMomentum(0.3, 0.1, equations)
        @test typeof(boundary_condition.hv_boundary(t)) == Tuple{RealT, RealT}
        @test BoundaryConditionMomentum(t -> 0.3, t -> 0.1, equations).hv_boundary(t) ==
              boundary_condition.hv_boundary(t)
        # Here we only check the type since 0.1f0 != 0.1
        @test typeof(BoundaryConditionMomentum(0.3, 0.1f0, equations).hv_boundary(t)) ==
              typeof(boundary_condition.hv_boundary(t))

        @test_throws ArgumentError BoundaryConditionMomentum(t -> 0.3 * t, t -> 1,
                                                             equations)
        @test_throws ArgumentError BoundaryConditionMomentum(t -> 0.3 * t, t -> 1.0f0,
                                                             equations)
    end

    let
        equations = ShallowWaterEquations1D(gravity = 9.81)
        u_inner = SVector(1.0, 0.3, 0.1)
        t = 1.0
        RealT = typeof(equations.gravity)

        # Check that the boundary condition functions have the correct output type
        boundary_condition = BoundaryConditionWaterHeight(1.0, equations)
        @test typeof(boundary_condition.h_boundary(t)) == RealT
        @test BoundaryConditionWaterHeight(t -> 1.0, equations).h_boundary(t) ==
              boundary_condition.h_boundary(t)
        @test BoundaryConditionWaterHeight(1, equations).h_boundary(t) ==
              boundary_condition.h_boundary(t)
        @test BoundaryConditionWaterHeight(1.0f0, equations).h_boundary(t) ==
              boundary_condition.h_boundary(t)

        @test_throws ArgumentError BoundaryConditionWaterHeight(t -> 1, equations)

        boundary_condition = BoundaryConditionMomentum(0.3, equations)
        @test typeof(boundary_condition.hv_boundary(t)) == RealT
        @test BoundaryConditionMomentum(t -> 0.3, equations).hv_boundary(t) ==
              boundary_condition.hv_boundary(t)
        # Here we only check the type since 0.1f0 != 0.1
        @test typeof(BoundaryConditionMomentum(0.3f0, equations).hv_boundary(t)) ==
              typeof(boundary_condition.hv_boundary(t))

        @test_throws ArgumentError BoundaryConditionMomentum(t -> 0.3f0,
                                                             equations)
    end
end

# Check consistency for conservative two-point fluxes (f(u, u) = f(u))
@timed_testset "Consistency check for SWME fluxes" begin
    equations = ShallowWaterMomentEquations1D(gravity = 9.81, n_moments = 2)
    equations_lin = ShallowWaterLinearizedMomentEquations1D(gravity = 9.81,
                                                            n_moments = 2)

    u = SVector(0.7, 0.3, 0.15, 0.15, 0.1)

    @test flux_careaga_etal(u, u, 1, equations) ≈ flux(u, 1, equations)
    @test flux_careaga_etal(u, u, 1, equations_lin) ≈ flux(u, 1, equations_lin)
end

# Test that zeroth order shifted legendre polynomial is constant and that the derivative is zero
@timed_testset "Shifted Legendre Polynomial" begin
    # Test for n=0
    poly, deriv = TrixiShallowWater.shifted_legendre_polynomial_and_derivative(0, 0.1)
    @test poly ≈ 1
    @test deriv ≈ 0
end

# Test that for b=constant, the dissipation terms return the same output.
@testset "Consistency check for DissipationLaxFriedrichsEntropyVariables" begin
    @timed_testset "ShallowWaterEquations2D" begin
        equations = ShallowWaterEquations2D(gravity = 9.81)
        u_ll = SVector(0.7, 0.3, 0.2, 0.2)
        u_rr = SVector(1.5, 0.1, -0.1, 0.2)
        @test DissipationLaxFriedrichsEntropyVariables()(u_ll, u_rr, 1, equations) ≈
              DissipationLocalLaxFriedrichs()(u_ll, u_rr, 1, equations)
    end

    @timed_testset "ShalloWaterMultiLayerEquations2D (single layer)" begin
        equations = ShallowWaterMultiLayerEquations2D(gravity = 9.81, rhos = (1.0))
        u_ll = SVector(0.7, 0.3, 0.2, 0.1)
        u_rr = SVector(1.5, 0.1, -0.1, 0.1)
        @test DissipationLaxFriedrichsEntropyVariables()(u_ll, u_rr, 1, equations) ≈
              DissipationLocalLaxFriedrichs()(u_ll, u_rr, 1, equations)

        # For a single layer the dissipation should be consistent with the 2D SWE
        u_ll = SVector(0.7, 0.3, 0.2, 0.1)
        u_rr = SVector(1.5, 0.1, -0.1, 0.2)
        equations_swe = ShallowWaterEquations2D(gravity = 9.81)
        @test DissipationLaxFriedrichsEntropyVariables()(u_ll, u_rr, 1, equations) ≈
              DissipationLaxFriedrichsEntropyVariables()(u_ll, u_rr, 1, equations_swe)
    end

    @timed_testset "ShallowWaterMomentEquations1D" begin
        equations = ShallowWaterMomentEquations1D(gravity = 9.81, n_moments = 2)
        equations_lin = ShallowWaterLinearizedMomentEquations1D(gravity = 9.81,
                                                                n_moments = 2)
        u_ll = SVector(0.7, 0.3, 0.15, 0.15, 0.1)
        u_rr = SVector(1.5, 0.1, 0.25, 0.35, 0.1)

        diss_lf = DissipationLocalLaxFriedrichs()
        diss_ec = DissipationLaxFriedrichsEntropyVariables()

        @test diss_lf(u_ll, u_rr, 1, equations) ≈ diss_ec(u_ll, u_rr, 1, equations)
        @test diss_lf(u_ll, u_rr, 1, equations_lin) ≈
              diss_ec(u_ll, u_rr, 1, equations_lin)
    end
end

@timed_testset "Lax-Friedrichs and HLL fluxes with variables constant in time" begin
    λ = 2.5
    dissipation = DissipationGlobalLaxFriedrichs(λ)
    splitting = SplittingGlobalLaxFriedrichs(λ)
    flux_upwind = FluxUpwind(splitting)
    flux_dissipation = FluxPlusDissipation(flux_central, dissipation)
    # Use fixed wave speed estimates to test the fluxes independently of the equations
    dissipation_llf = DissipationLocalLaxFriedrichs((u_ll, u_rr, orientation_or_normal_direction,
                                                    equations) -> λ)
    λ_min, λ_max = -1.5, 2.0
    flux_hll = FluxHLL((u_ll, u_rr, orientation_or_normal_direction,
                       equations) -> (λ_min, λ_max))

    directions_1d = (1, SVector(-1.5))
    directions_2d = (1, 2, SVector(0.6, -0.8), SVector(1.5, 2.0))
    # Equations together with the number of variables that are constant in time
    # and the orientations / normal directions to test
    equations_list = [(ShallowWaterEquations1D(gravity = 9.81), 1, directions_1d),
        (ShallowWaterEquations2D(gravity = 9.81), 1, directions_2d),
        (ShallowWaterEquationsQuasi1D(gravity = 9.81), 2, directions_1d),
        (ShallowWaterTwoLayerEquations1D(gravity = 9.81, rho_upper = 0.9,
                                         rho_lower = 1.0), 1, directions_1d),
        (ShallowWaterTwoLayerEquations2D(gravity = 9.81, rho_upper = 0.9,
                                         rho_lower = 1.0), 1, directions_2d),
        (ShallowWaterMultiLayerEquations1D(gravity = 9.81, rhos = (0.8, 0.9, 1.0)), 1,
         directions_1d),
        (ShallowWaterMultiLayerEquations2D(gravity = 9.81, rhos = (0.9, 1.0)), 1,
         directions_2d),
        (ShallowWaterMomentEquations1D(gravity = 9.81, n_moments = 2), 1,
         directions_1d),
        (ShallowWaterLinearizedMomentEquations1D(gravity = 9.81, n_moments = 2), 1,
         directions_1d),
        (HyperbolicSainteMarieEquations1D(gravity = 9.81), 1, directions_1d),
        # The sediment height `h_b` is evolved in time
        (ShallowWaterExnerEquations1D(gravity = 9.81, rho_f = 0.9, rho_s = 1.0,
                                      porosity = 0.4,
                                      sediment_model = GrassModel(A_g = 0.01)), 0,
         directions_1d),
        (ShallowWaterExnerEquations2D(gravity = 9.81, rho_f = 0.9, rho_s = 1.0,
                                      porosity = 0.4,
                                      sediment_model = GrassModel(A_g = 0.01)), 0,
         directions_2d)]

    for (equations, n_static, directions) in equations_list
        n = nvariables(equations)
        @test TrixiShallowWater.nstaticvariables(equations) == n_static
        u_ll = SVector(ntuple(i -> 0.5 + 0.1 * i, n))
        u_rr = SVector(ntuple(i -> 0.7 + 0.2 * i^2 / n, n))
        evolved = 1:(n - n_static)
        static = (n - n_static + 1):n
        for orientation_or_normal_direction in directions
            if orientation_or_normal_direction isa Integer
                scaling = 1
            else
                scaling = sqrt(sum(abs2, orientation_or_normal_direction))
            end

            # No dissipation is added to the variables that are constant in time
            diss = dissipation(u_ll, u_rr, orientation_or_normal_direction, equations)
            @test iszero(diss[static])
            @test diss[evolved] ≈ -0.5 * λ * scaling * (u_rr - u_ll)[evolved]

            diss = dissipation_llf(u_ll, u_rr, orientation_or_normal_direction,
                                   equations)
            @test iszero(diss[static])
            @test diss[evolved] ≈ -0.5 * λ * (u_rr - u_ll)[evolved]

            f_ll = flux(u_ll, orientation_or_normal_direction, equations)
            f_rr = flux(u_rr, orientation_or_normal_direction, equations)
            f_hll = flux_hll(u_ll, u_rr, orientation_or_normal_direction, equations)
            f_hll_expected = (λ_max * f_ll - λ_min * f_rr +
                              λ_min * λ_max * (u_rr - u_ll)) / (λ_max - λ_min)
            @test iszero(f_hll[static])
            @test f_hll[evolved] ≈ f_hll_expected[evolved]

            fm, fp = splitting(u_ll, orientation_or_normal_direction, equations)
            f = flux(u_ll, orientation_or_normal_direction, equations)
            @test iszero(fm[static])
            @test iszero(fp[static])
            @test fm[evolved] ≈ 0.5 * (f - λ * scaling * u_ll)[evolved]
            @test fp[evolved] ≈ 0.5 * (f + λ * scaling * u_ll)[evolved]
            @test fm + fp ≈ f

            # `FluxUpwind` is not implemented for `normal_direction`s in 1D
            if orientation_or_normal_direction isa Integer ||
               Trixi.ndims(equations) == 2
                @test flux_upwind(u_ll, u_rr, orientation_or_normal_direction,
                                  equations) ≈
                      flux_dissipation(u_ll, u_rr, orientation_or_normal_direction,
                                       equations)
            end
        end
    end
end
end # Unit tests

end # module
