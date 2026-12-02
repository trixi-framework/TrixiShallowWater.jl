using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# Circular dam break: see setup_dam_break_2d.jl for details on the test case.
#
# Same restart/callback structure as elixir_shallowwater_moments_stone_throw_2d.jl

trixi_include(@__MODULE__, joinpath(@__DIR__, "setup_dam_break_2d.jl"))

###############################################################################
# ODE solver
tspan = (0.0, 1.5)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks
summary_callback = SummaryCallback()

output_directory = "out_dam_break"

analysis_interval = 100
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory,
                                     extra_analysis_integrals = (entropy,))

alive_callback = AliveCallback(analysis_interval = analysis_interval)

# Frequent saves for a smooth animation over the short tspan, dt=0.02 gives ~75 frames
save_solution = SaveSolutionCallback(dt = 0.02, save_initial_solution = true,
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
