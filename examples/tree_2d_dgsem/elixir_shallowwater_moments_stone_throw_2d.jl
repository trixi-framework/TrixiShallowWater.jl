using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# Semidiscretization of the 2D shallow water moment equations (nonlinear model, SWME).
# Direct 2D extension of elixir_shallowwater_moments_stone_throw.jl from the 1D
# reproducibility repository (Careaga, Ersing, Winters zenodo.org/records/20441641),
# which is Example 4 ("Lake-at-rest test") of the 1D paper.
#
# Setup (mesh, equations, solver, semi) lives in setup_stone_throw_2d.jl, shared with the
# restart-based plotting scripts. Using trixi_include (not plain include) here, together with
# replace_assignments_recursive=true on the OUTER trixi_include call, lets overrides like
# `surface_flux=...` or `equations=...` reach into this nested file's assignments, a plain
# `include` would be invisible to trixi_include's override mechanism entirely.

trixi_include(@__MODULE__, joinpath(@__DIR__, "setup_stone_throw_2d.jl"))

###############################################################################
# ODE solver
tspan = (0.0, 8000.0)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks
summary_callback = SummaryCallback()

# Exposed as a top-level variable so `trixi_include(...; output_directory="out_nwb")` can
# redirect WB vs NWB runs to separate folders, otherwise both write to "out" by default and
# a second run's analysis.dat silently overwrites the first run's
output_directory = "out_wb"

analysis_interval = 1000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory,
                                     extra_analysis_integrals = (entropy,
                                                                 lake_at_rest_error))

alive_callback = AliveCallback(analysis_interval = analysis_interval)

save_solution = SaveSolutionCallback(dt = 100.0, save_initial_solution = true,
                                     save_final_solution = true,
                                     output_directory = output_directory)
stepsize_callback = StepsizeCallback(cfl = 0.9)

# Saves a restart_%09d.h5 file at the final timestep. restart files can be reloaded via
# `load_restart_file(semi, restart_file)` to get back the raw solution vector without re-running the simulation.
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
