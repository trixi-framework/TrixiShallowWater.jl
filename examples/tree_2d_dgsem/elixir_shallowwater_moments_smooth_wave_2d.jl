using OrdinaryDiffEqSSPRK, OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# Semidiscretization of the 2D shallow water moment equations.
# Direct 2D extension of elixir_shallowwater_moments_smooth_wave.jl from the 1D
# reproducibility repository (Careaga, Ersing, Winters zenodo.org/records/20441641),
# Example 1 ("Smooth wave with friction effect") of the 1D paper.

# Uses the full nonlinear model (ShallowWaterMomentEquations2D)
# Setup (mesh, equations, solver, semi) lives in setup_smooth_wave_2d.jl, shared with the
# restart-based plotting script. Using trixi_include (not plain include) here, together with
# replace_assignments_recursive=true on the OUTER trixi_include call, lets overrides like
# `basis=...` or `output_directory=...` reach into this nested file's assignments, a plain
# `include` would be invisible to trixi_include's override mechanism entirely.

trixi_include(@__MODULE__, joinpath(@__DIR__, "setup_smooth_wave_2d.jl"))

###############################################################################
# ODE solver
tspan = (0.0, 2.0)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks
summary_callback = SummaryCallback()

# Exposed as a top-level variable so `trixi_include(...; output_directory="out_p3")` can
# redirect each polynomial degree's run to its own folder, otherwise every run writes to
# "out" by default and each one overwrites the last
output_directory = "out"

analysis_interval = 10
extra_analysis_integrals = (entropy,)
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     save_analysis = true,
                                     output_directory = output_directory,
                                     extra_analysis_integrals = extra_analysis_integrals)
alive_callback = AliveCallback(analysis_interval = analysis_interval)
save_solution = SaveSolutionCallback(interval = 200, save_initial_solution = true,
                                     save_final_solution = true,
                                     output_directory = output_directory)
stepsize_callback = StepsizeCallback(cfl = 0.9)

# Saves a restart_%09d.h5 file at the final timestep. interval must be > 0 or
# save_final_restart is silently ignored, Trixi's condition is `interval > 0 &&
# (periodic || (save_final_restart && isfinished))`, so interval=0 (the default) short-circuits
# the whole thing to false, final save included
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
