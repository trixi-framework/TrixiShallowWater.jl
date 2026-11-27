using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# 2D radial version of the smooth-wave-with-friction test. See
# setup_smooth_wave_radial_2d.jl for more details.
#
# Same restart/callback structure as elixir_shallowwater_moments_smooth_wave_2d.jl

trixi_include(@__MODULE__, joinpath(@__DIR__, "setup_smooth_wave_radial_2d.jl"))

###############################################################################
# ODE solver
# same tspan as the x-only test, for a fair cost comparison
tspan = (0.0, 2.0)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks
summary_callback = SummaryCallback()

output_directory = "out_smooth_wave_radial"

analysis_interval = 10
extra_analysis_integrals = (entropy,)
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory,
                                     extra_analysis_integrals = extra_analysis_integrals)
alive_callback = AliveCallback(analysis_interval = analysis_interval)
save_solution = SaveSolutionCallback(dt = 0.02, save_initial_solution = true,
                                     save_final_solution = true,
                                     output_directory = output_directory)   # dt-based (not
                                     # interval=200 timesteps): this run only took 250 total
                                     # timesteps, so a timestep-count interval gave only 3
                                     # snapshots total (initial, one mid-run, final). With
                                     # dt=0.02 over tspan=2.0 gives ~100 evenly-spaced frames instead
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
            callback = callbacks,);