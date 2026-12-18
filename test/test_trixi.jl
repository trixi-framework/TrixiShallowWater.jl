using TrixiTest

macro test_trixi_include(expr, args...)
    local add_to_additional_ignore_content = [
        # We need to ignore steady state information reported by our callbacks
        r"┌ Info:   Steady state tolerance reached\n│   steady_state_callback .+\n└   t = .+\n",
        # Ignore deprecation warnings from OrdinaryDiffEq
        r"┌ Warning: Passing `stage_limiter!` to the algorithm constructor is deprecated; pass `stage_limiter` as a keyword argument to `solve`/`init` instead\.\n│   caller = .+\n└ @ Core .+\n",
        # NOTE: These warnings arose from Julia 1.10 onwards
        r"WARNING: Method definition .* in module .* at .* overwritten .*.\n",
        # Ignore TrixiBase's note that an overridden assignment is set in a nested elixir
        # (e.g., `initial_refinement_level` in a `setup_*.jl` file included by the elixir)
        r"┌ Warning: assignments .* not found in .*, but nested trixi_include calls detected\. They may be used in nested files\.\n└ @ TrixiBase .+\n"
    ]
    args = append_to_kwargs(args, :additional_ignore_content,
                            add_to_additional_ignore_content)
    ex = quote
        @test_trixi_include_base($expr, $(args...))
    end
    return esc(ex)
end
