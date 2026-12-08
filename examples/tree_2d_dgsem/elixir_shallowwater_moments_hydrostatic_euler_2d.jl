using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# See setup_hydrostatic_euler_2d.jl for more details: this compares SWME against the
# exact stationary hydrostatic Euler solution of Boulanger, Bristeau & Sainte-Marie (2013),
# Proposition 3.1, by checking whether SWME's own surface velocity/height stay close to the
# (constant, since the true solution is stationary) exact values over time.

trixi_include(@__MODULE__, joinpath(@__DIR__, "setup_hydrostatic_euler_2d.jl"))

###############################################################################
# ODE solver
# long enough to see whether any drift develops, given this checks long-time
# preservation of a steady state, not a fast transient
tspan = (0.0, 5.0)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks
summary_callback = SummaryCallback()

output_directory = "out_hydrostatic_euler"

analysis_interval = 100
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory,
                                     extra_analysis_integrals = (entropy,))

alive_callback = AliveCallback(analysis_interval = analysis_interval)

# Frequent-enough saves to see any drift develop over the run
save_solution = SaveSolutionCallback(dt = 0.1, save_initial_solution = true,
                                     save_final_solution = true,
                                     output_directory = output_directory)
stepsize_callback = StepsizeCallback(cfl = 0.9)

restart_callback = SaveRestartCallback(interval = 1_000_000, save_final_restart = true,
                                       output_directory = output_directory)

callbacks = CallbackSet(summary_callback, analysis_callback, alive_callback, save_solution,
                        stepsize_callback, restart_callback)
###############################################################################
# run the simulation

sol = solve(ode,
            CarpenterKennedy2N54(williamson_condition = false);
            dt = 1.0,              # solve needs some value here but it will be overwritten by the stepsize_callback
            ode_default_options()...,
            callback = callbacks,
            maxiters = 10_000_000,);
