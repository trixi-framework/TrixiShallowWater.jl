using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# (x,y)-varying hydrostatic Euler comparison: see setup_hydrostatic_euler_xy_2d.jl
# for the full reasoning (Section 4 of Boulanger, Bristeau & Sainte-Marie 2013).

trixi_include(@__MODULE__, joinpath(@__DIR__, "setup_hydrostatic_euler_xy_2d.jl"))

###############################################################################
# ODE solver
# same tspan as setup_hydrostatic_euler_2d.jl, for comparison
tspan = (0.0, 5.0)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks
summary_callback = SummaryCallback()

output_directory = "out_hydrostatic_euler_xy"

analysis_interval = 100
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory,
                                     extra_analysis_integrals = (entropy,))

alive_callback = AliveCallback(analysis_interval = analysis_interval)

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
