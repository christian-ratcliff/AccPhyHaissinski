# """
#     Inverse solver using Optim.jl.

#     Minimises L(x) = (f(x) - target)² using BFGS with exact AD gradients.
#     Includes a verification routine that cross-checks the solution against
#     multiple independent random seeds and finite differences.

# # Example:
#     result = inverse_solve(:voltage, :std, 5.6, cfg, params)
#     verify_solution(result, cfg, params)
# """

# using Printf
# using Optim

# # =============================================================================
# # RESULT
# # =============================================================================

# struct InverseResult
#     converged::Bool
#     param_name::Symbol
#     dist_param::Symbol
#     target_value::Float64
#     solved_param::Float64
#     achieved_value::Float64
#     residual::Float64
#     optim_result::Optim.OptimizationResults   # full Optim output
# end

# function Base.show(io::IO, r::InverseResult)
#     status = r.converged ? "✓ CONVERGED" : "✗ NOT CONVERGED"
#     println(io, "InverseResult: $status")
#     @printf(io, "  Solved: %s = %.6e\n", r.param_name, r.solved_param)
#     @printf(io, "  Target: %s = %.6e\n", r.dist_param, r.target_value)
#     @printf(io, "  Achieved: %.6e  (residual = %.2e)\n", r.achieved_value, r.residual)
#     @printf(io, "  Optim iterations: %d,  f evals: %d,  g evals: %d\n",
#             Optim.iterations(r.optim_result),
#             Optim.f_calls(r.optim_result),
#             Optim.g_calls(r.optim_result))
# end

# # =============================================================================
# # SINGLE ENZYME CALL → (f, df/dx)
# # =============================================================================

# function _fdf(forward_fn, x::Float64, cfg::SimulationConfig,
#               z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#               random_vals::Vector{Float64},
#               buffers::EnzymeBuffers{Float64},
#               shadow::EnzymeBuffers{Float64})
#     zero_shadow!(shadow)
#     r = Enzyme.autodiff(
#         Enzyme.ForwardWithPrimal, forward_fn,
#         Enzyme.Duplicated(x, 1.0),
#         Enzyme.Const(cfg), Enzyme.Const(z_init),
#         Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
#         Enzyme.Duplicated(buffers, shadow)
#     )
#     return r[2], r[1]   # (value, derivative)
# end

# # =============================================================================
# # INVERSE SOLVE — Optim.jl BFGS
# # =============================================================================

# """
#     inverse_solve(input_param, dist_param, target, cfg, params;
#                   seed=42, method=BFGS(), verbose=true, optim_opts...)

# Find `x` such that `f(x) ≈ target` by minimising `L(x) = (f(x) - target)²`.

# Uses Optim.jl with exact gradient `dL/dx = 2(f-target) × df/dx` from Enzyme.
# Default method is BFGS; any Optim.jl method works.

# # Arguments
# - `input_param::Symbol`: `:peak_current`, `:rf_frequency`, `:voltage`, `:energy`
# - `dist_param::Symbol`: `:std`, `:mean`, `:skewness`, `:kurtosis`
# - `target::Float64`: desired output value
# - `seed::Int=42`: random seed (fixed → deterministic landscape)
# - `method`: Optim.jl method (default `BFGS()`)
# - `verbose::Bool=true`: print result summary
# - `optim_opts...`: forwarded to `Optim.Options` (e.g. `iterations=200`, `g_tol=1e-12`)
# """
# function inverse_solve(input_param::Symbol, dist_param::Symbol,
#                        target::Float64, cfg::SimulationConfig, params;
#                        seed::Int=42, method=BFGS(),
#                        verbose::Bool=true, optim_opts...)

#     x0 = _get_param_value(input_param, cfg, params)
#     forward_fn = _get_forward_fn(dist_param, input_param)

#     # Fixed realization → deterministic f(x)
#     z_init, ΔE_init, random_vals = generate_initial_conditions(
#         cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
#     )
#     buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     shadow  = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

#     # Optimise in normalised coordinates: x̃ = x / x₀
#     # This ensures dL/dx̃ = x₀ × dL/dx is O(1) regardless of parameter scale.
#     x_scale = abs(x0)

#     # Cache to avoid redundant Enzyme calls — Optim often calls f and g! at the same x̃
#     _cache_xt = [NaN]
#     _cache_f  = [0.0]
#     _cache_g  = [0.0]

#     function _update_cache!(xtvec)
#         if xtvec[1] != _cache_xt[1]
#             x_phys = xtvec[1] * x_scale
#             f_val, df_dx = _fdf(forward_fn, x_phys, cfg, z_init, ΔE_init, random_vals, buffers, shadow)
#             residual = f_val - target
#             _cache_xt[1] = xtvec[1]
#             _cache_f[1]  = residual^2
#             # Chain rule: dL/dx̃ = dL/dx × dx/dx̃ = 2*res*df/dx × x_scale
#             _cache_g[1]  = 2.0 * residual * df_dx * x_scale
#         end
#     end

#     function f_obj(xtvec)
#         _update_cache!(xtvec)
#         return _cache_f[1]
#     end

#     function g_obj!(G, xtvec)
#         _update_cache!(xtvec)
#         G[1] = _cache_g[1]
#         return nothing
#     end

#     opts = Optim.Options(; iterations=200, g_tol=1e-14, allow_f_increases=true,
#                            optim_opts...)

#     opt_result = optimize(f_obj, g_obj!, [x0 / x_scale], method, opts)

#     x_sol = Optim.minimizer(opt_result)[1] * x_scale   # back to physical

#     # Evaluate at solution
#     f_sol = forward_fn(x_sol, cfg, z_init, ΔE_init, random_vals,
#                        create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins))
#     res = abs(f_sol - target)
#     converged = res < 1e-3

#     result = InverseResult(converged, input_param, dist_param, target,
#                            x_sol, f_sol, res, opt_result)

#     if verbose; println(result); end
#     return result
# end

# # =============================================================================
# # VERIFICATION
# # =============================================================================

# """
#     verify_solution(result::InverseResult, cfg, params;
#                     n_seeds=20, fd_rel_ε=1e-6, verbose=true)

# Verify an inverse solve solution by:

# 1. **Multi-seed check**: Run the forward simulation at the solved parameter
#    with `n_seeds` independent random seeds. Reports mean, std, and whether
#    the target falls within the distribution. This confirms the solution
#    isn't an artifact of the particular seed used during optimisation.

# 2. **Finite difference check**: Compare the Enzyme AD derivative at the
#    solution point against a central finite difference. Agreement confirms
#    the gradient that drove the optimiser was correct.

# 3. **Neighbourhood check**: Evaluate f(x) at x ± 5% and x ± 10% to confirm
#    the solution is a proper minimum of |f(x) - target| and not a saddle point
#    or local artefact.

# Returns a NamedTuple with all diagnostic data.
# """
# function verify_solution(result::InverseResult, cfg::SimulationConfig, params;
#                          n_seeds::Int=20, fd_rel_ε::Float64=1e-6,
#                          verbose::Bool=true)

#     x_sol = result.solved_param
#     target = result.target_value
#     forward_fn = _get_forward_fn(result.dist_param, result.param_name)

#     if verbose
#         println("\n" * "="^70)
#         @printf("VERIFICATION: %s = %.6e  →  %s = %.6f\n",
#                 result.param_name, x_sol, result.dist_param, target)
#         println("="^70)
#     end

#     # ── 1. Multi-seed cross-validation ───────────────────────────────────────
#     seed_values = Float64[]
#     for s in 1:n_seeds
#         seed = 7000 + s * 97   # different from optimisation seed
#         z, ΔE, rv = generate_initial_conditions(
#             cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
#         )
#         buf = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#         f = forward_fn(x_sol, cfg, z, ΔE, rv, buf)
#         push!(seed_values, f)
#     end

#     μ = mean(seed_values)
#     σ = std(seed_values)
#     sem = σ / sqrt(n_seeds)
#     target_within_2σ = abs(μ - target) < 2 * σ

#     if verbose
#         println("\n  1. MULTI-SEED CHECK ($n_seeds seeds, independent of optimisation seed)")
#         @printf("     f(x_sol) across seeds: %.6f ± %.6f  (SEM = %.6f)\n", μ, σ, sem)
#         @printf("     Target: %.6f\n", target)
#         @printf("     |mean - target| = %.4e  (%.2f σ)\n", abs(μ - target), abs(μ - target) / σ)
#         println("     Target within ±2σ of mean: ", target_within_2σ ? "✓ YES" : "✗ NO")
#     end

#     # ── 2. AD vs FD derivative check ────────────────────────────────────────
#     # At the solution, df/dx ≈ 0 and both AD/FD measure noise.
#     x_check = _get_param_value(result.param_name, cfg, params)
#     z0, ΔE0, rv0 = generate_initial_conditions(
#         cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 42
#     )
#     buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     shadow  = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

#     _, ad_deriv = _fdf(forward_fn, x_check, cfg, z0, ΔE0, rv0, buffers, shadow)

#     ε = abs(x_check) * fd_rel_ε
#     buf_p = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     buf_m = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     f_plus  = forward_fn(x_check + ε, cfg, z0, ΔE0, rv0, buf_p)
#     f_minus = forward_fn(x_check - ε, cfg, z0, ΔE0, rv0, buf_m)
#     fd_deriv = (f_plus - f_minus) / (2ε)

#     deriv_err = abs(ad_deriv - fd_deriv)
#     deriv_scale = max(abs(ad_deriv), abs(fd_deriv))
#     deriv_rel = deriv_scale > 0 ? deriv_err / deriv_scale * 100 : 0.0
#     deriv_ok = deriv_rel < 5.0

#     if verbose
#         println("\n  2. GRADIENT CHECK (AD vs FD at initial guess, where df/dx is non-trivial)")
#         @printf("     x_check = %.6e  (initial config value)\n", x_check)
#         @printf("     AD  df/dx: %+.6e\n", ad_deriv)
#         @printf("     FD  df/dx: %+.6e  (rel_ε = %.0e)\n", fd_deriv, fd_rel_ε)
#         @printf("     |AD - FD| = %.2e  (%.2f%%)\n", deriv_err, deriv_rel)
#         println("     Agreement < 5%: ", deriv_ok ? "✓ YES" : "✗ NO")
#     end

#     # ── 3. Neighbourhood check ───────────────────────────────────────────────
#     offsets = [-0.10, -0.05, 0.0, +0.05, +0.10]
#     nbr_values = Float64[]
#     nbr_residuals = Float64[]

#     for δ in offsets
#         x_try = x_sol * (1.0 + δ)
#         buf = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#         f_try = forward_fn(x_try, cfg, z0, ΔE0, rv0, buf)
#         push!(nbr_values, f_try)
#         push!(nbr_residuals, abs(f_try - target))
#     end

#     sol_is_best = argmin(nbr_residuals) == 3   # index 3 = offset 0.0

#     if verbose
#         println("\n  3. NEIGHBOURHOOD CHECK")
#         for (i, δ) in enumerate(offsets)
#             marker = i == 3 ? " ◀ solution" : ""
#             @printf("     x × %.2f = %.4e  →  f = %.6f  |res| = %.4e%s\n",
#                     1.0 + δ, x_sol * (1.0 + δ), nbr_values[i], nbr_residuals[i], marker)
#         end
#         println("     Solution has smallest residual: ", sol_is_best ? "✓ YES" : "✗ NO")
#     end

#     # ── Summary ──────────────────────────────────────────────────────────────
#     all_pass = target_within_2σ && deriv_ok && sol_is_best

#     if verbose
#         println("\n  " * "─"^60)
#         if all_pass
#             println("  VERIFICATION PASSED ✓")
#         else
#             println("  VERIFICATION: ISSUES FOUND")
#             !target_within_2σ && println("    ⚠  Target outside ±2σ of multi-seed mean")
#             !deriv_ok         && println("    ⚠  AD/FD derivative disagreement > 5%")
#             !sol_is_best      && println("    ⚠  Solution not best in neighbourhood")
#         end
#     end

#     return (
#         seed_mean = μ, seed_std = σ, seed_sem = sem, seed_values = seed_values,
#         target_within_2σ = target_within_2σ,
#         ad_deriv = ad_deriv, fd_deriv = fd_deriv, deriv_rel_error = deriv_rel,
#         deriv_ok = deriv_ok,
#         nbr_offsets = offsets, nbr_values = nbr_values, nbr_residuals = nbr_residuals,
#         sol_is_best = sol_is_best,
#         all_pass = all_pass
#     )
# end

# # =============================================================================
# # SENSITIVITY REPORT
# # =============================================================================

# function sensitivity_report(cfg::SimulationConfig, params;
#                             seed::Int=42,
#                             dist_params::Vector{Symbol}=[:std, :mean],
#                             input_params::Vector{Symbol}=[:voltage, :energy, :peak_current, :rf_frequency])

#     z_init, ΔE_init, random_vals = generate_initial_conditions(
#         cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
#     )
#     buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     shadow  = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

#     println("\n" * "="^70)
#     println("SENSITIVITY REPORT")
#     println("="^70)

#     results = Dict{Tuple{Symbol,Symbol}, NamedTuple}()

#     for dp in dist_params
#         for ip in input_params
#             pval = _get_param_value(ip, cfg, params)
#             deriv, output = compute_distribution_derivative(
#                 dp, ip, pval, cfg, z_init, ΔE_init, random_vals, buffers; shadow=shadow
#             )
#             norm_sens = abs(output) > 1e-30 ? deriv * pval / output : NaN
#             results[(dp, ip)] = (deriv=deriv, output=output, param_value=pval,
#                                  normalized_sensitivity=norm_sens)
#             @printf("  d(%s)/d(%s) = %+.6e   [norm_sens = %+.4f]\n",
#                     dp, ip, deriv, norm_sens)
#         end
#     end
#     return results
# end

# # =============================================================================
# # PLOTTING — SENSITIVITY REPORT
# # =============================================================================

# """
#     plot_sensitivity(sens_results, filename)

# Horizontal bar chart of normalized sensitivities from `sensitivity_report()`.
# """
# function plot_sensitivity(sens_results::Dict, filename::String="sensitivity_report.png")
#     ensure_plot_dir()

#     # Group by dist_param  
#     all_keys = collect(keys(sens_results))
#     dist_params = unique([k[1] for k in all_keys])
#     input_params = unique([k[2] for k in all_keys])
#     # Sort by string representation for consistent ordering
#     sort!(dist_params, by=string)
#     sort!(input_params, by=string)

#     n_dp = length(dist_params)
#     fig = Figure(size=(500 * n_dp, 400))

#     for (col, dp) in enumerate(dist_params)
#         ip_labels = String[]
#         ns_vals = Float64[]
#         for ip in input_params
#             key = (dp, ip)
#             haskey(sens_results, key) || continue
#             push!(ip_labels, string(ip))
#             push!(ns_vals, sens_results[key].normalized_sensitivity)
#         end

#         colors = [v >= 0 ? :steelblue : :coral for v in ns_vals]

#         ax = Axis(fig[1, col],
#                   title="Normalized Sensitivity: $(dp)",
#                   xlabel="(x/f) × df/dx",
#                   yticks=(1:length(ip_labels), ip_labels))

#         barplot!(ax, 1:length(ip_labels), ns_vals, direction=:x, color=colors)
#         vlines!(ax, [0], color=:black, linewidth=1)
#     end

#     filepath = joinpath(PLOT_DIR, filename)
#     save(filepath, fig)
#     println("  Saved: $filepath")
#     return fig
# end

# # =============================================================================
# # PLOTTING — FORWARD DERIVATIVES (AD vs FD)
# # =============================================================================

# """
#     plot_forward_derivatives(deriv_data, filename)

# Bar chart comparing AD vs FD derivatives for each parameter.

# `deriv_data` should be a vector of NamedTuples:
#     [(name="V", ad=..., fd=...), ...]
# """
# function plot_forward_derivatives(deriv_data::Vector, filename::String="forward_derivatives.png")
#     ensure_plot_dir()

#     n = length(deriv_data)
#     names = [d.name for d in deriv_data]
#     ad_vals = [d.ad for d in deriv_data]
#     fd_vals = [d.fd for d in deriv_data]
#     rel_errs = [abs(d.ad - d.fd) / max(abs(d.ad), abs(d.fd)) * 100 for d in deriv_data]

#     fig = Figure(size=(900, 450))

#     # Left: derivative values (AD and FD side by side, log scale on magnitude)
#     ax1 = Axis(fig[1, 1], title="d(σ_E)/d(param): AD vs FD",
#                xlabel="Parameter", ylabel="|Derivative|",
#                xticks=(1:n, names), yscale=log10)
#     dodge = 0.2
#     barplot!(ax1, (1:n) .- dodge, abs.(ad_vals), width=0.35, color=:steelblue, label="AD (Enzyme)")
#     barplot!(ax1, (1:n) .+ dodge, abs.(fd_vals), width=0.35, color=:coral, label="FD (central)")
#     # Add sign indicators
#     for i in 1:n
#         sign_str = ad_vals[i] >= 0 ? "+" : "−"
#         text!(ax1, Float64(i), abs(ad_vals[i]) * 2.0,
#               text=sign_str, fontsize=12, align=(:center, :bottom))
#     end
#     axislegend(ax1, position=:rt)

#     # Right: relative error bars
#     ax2 = Axis(fig[1, 2], title="Relative Error |AD − FD| / max(|AD|,|FD|)",
#                xlabel="Parameter", ylabel="Relative Error (%)",
#                xticks=(1:n, names), yscale=log10)
#     barplot!(ax2, 1:n, rel_errs, color=:steelblue)
#     hlines!(ax2, [1.0], color=:red, linewidth=1, linestyle=:dash, label="1%")
#     axislegend(ax2, position=:rt)

#     filepath = joinpath(PLOT_DIR, filename)
#     save(filepath, fig)
#     println("  Saved: $filepath")
#     return fig
# end

# # =============================================================================
# # PLOTTING — INVERSE SOLVE LANDSCAPE + VERIFICATION
# # =============================================================================

# """
#     plot_inverse_result(result, verif, cfg, params, filename;
#                         n_sweep=30, sweep_range=0.3)

# Three-panel figure for a single inverse solve:
#   1. f(x) landscape — sweep x ± sweep_range around solution, show target line
#   2. Multi-seed histogram — distribution of f(x_sol) across seeds
#   3. Neighbourhood residuals — |f(x) - target| at x ± 5%, ±10%
# """
# function plot_inverse_result(result::InverseResult, verif::NamedTuple,
#                              cfg::SimulationConfig, params,
#                              filename::String;
#                              n_sweep::Int=30, sweep_range::Float64=0.3,
#                              seed::Int=42)
#     ensure_plot_dir()

#     x_sol = result.solved_param
#     target = result.target_value
#     forward_fn = _get_forward_fn(result.dist_param, result.param_name)

#     # Fixed realization for landscape sweep (same seed as solver)
#     z_init, ΔE_init, random_vals = generate_initial_conditions(
#         cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
#     )

#     # ── Sweep f(x) across a range covering both initial guess and solution ──
#     x0 = _get_param_value(result.param_name, cfg, params)
#     x_lo = min(x0, x_sol) * (1.0 - sweep_range)
#     x_hi = max(x0, x_sol) * (1.0 + sweep_range)
#     x_lo = max(x_lo, x0 * 0.01)  # stay positive
#     x_sweep = range(x_lo, x_hi, length=n_sweep)
#     f_sweep = Float64[]
#     for x in x_sweep
#         buf = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#         push!(f_sweep, forward_fn(x, cfg, z_init, ΔE_init, random_vals, buf))
#     end

#     # ── Figure ───────────────────────────────────────────────────────────────
#     status = result.converged ? "✓" : "✗"
#     fig = Figure(size=(1400, 450))

#     Label(fig[0, :],
#           "$status  $(result.param_name) → $(result.dist_param) = $(round(target, digits=4))   " *
#           "(solved: $(result.param_name) = $(@sprintf("%.4e", x_sol)),  |res| = $(@sprintf("%.2e", result.residual)))",
#           fontsize=16, font=:bold)

#     # Panel 1: Landscape
#     ax1 = Axis(fig[1, 1], title="f(x) Landscape",
#                xlabel=string(result.param_name), ylabel=string(result.dist_param))
#     lines!(ax1, collect(x_sweep), f_sweep, color=:steelblue, linewidth=2)
#     hlines!(ax1, [target], color=:red, linewidth=2, linestyle=:dash, label="target")
#     vlines!(ax1, [x_sol], color=:green, linewidth=1.5, linestyle=:dot, label="solution")
#     scatter!(ax1, [x_sol], [result.achieved_value], color=:green, markersize=12, marker=:star5)
#     # Mark initial guess
#     vlines!(ax1, [x0], color=:gray, linewidth=1, linestyle=:dashdot, label="initial guess")
#     axislegend(ax1, position=:rt)

#     # Panel 2: Multi-seed histogram
#     ax2 = Axis(fig[1, 2], title="Multi-Seed Distribution at Solution",
#                xlabel=string(result.dist_param, " value"), ylabel="Count")
#     hist!(ax2, verif.seed_values, bins=12, color=(:steelblue, 0.6))
#     vlines!(ax2, [target], color=:red, linewidth=2, linestyle=:dash, label="target")
#     vlines!(ax2, [verif.seed_mean], color=:black, linewidth=2, label="seed mean")
#     # ±2σ boundary lines
#     vlines!(ax2, [verif.seed_mean - 2*verif.seed_std], color=(:gray, 0.5), linewidth=1, linestyle=:dot)
#     vlines!(ax2, [verif.seed_mean + 2*verif.seed_std], color=(:gray, 0.5), linewidth=1, linestyle=:dot)
#     text!(ax2, 0.03, 0.95,
#           text="μ=$(@sprintf("%.4f", verif.seed_mean))±$(@sprintf("%.4f", verif.seed_std))\n" *
#                "target=$(@sprintf("%.4f", target))\n" *
#                "within 2σ: $(verif.target_within_2σ ? "✓" : "✗")",
#           space=:relative, fontsize=10, align=(:left, :top))
#     axislegend(ax2, position=:rt)

#     # Panel 3: Neighbourhood residuals
#     ax3 = Axis(fig[1, 3], title="Neighbourhood |f(x) − target|",
#                xlabel="x / x_sol", ylabel="|residual|")
#     offsets_x = [1.0 + δ for δ in verif.nbr_offsets]
#     colors3 = [i == 3 ? :green : :steelblue for i in 1:length(offsets_x)]
#     barplot!(ax3, 1:length(offsets_x), verif.nbr_residuals, color=colors3)
#     ax3.xticks = (1:length(offsets_x), ["$(@sprintf("%.2f", o))" for o in offsets_x])
#     # Mark solution bar
#     scatter!(ax3, [3], [verif.nbr_residuals[3]], color=:green, markersize=10, marker=:star5)
#     text!(ax3, 0.97, 0.95,
#           text="best at solution: $(verif.sol_is_best ? "✓" : "✗")",
#           space=:relative, fontsize=11, align=(:right, :top))

#     filepath = joinpath(PLOT_DIR, filename)
#     save(filepath, fig)
#     println("  Saved: $filepath")
#     return fig
# end

# # =============================================================================
# # PLOTTING — COMBINED VERIFICATION SUMMARY
# # =============================================================================

# """
#     plot_verification_summary(names, results, verifs, filename)

# Dashboard showing pass/fail for all verification checks across multiple solves.
# """
# function plot_verification_summary(names::Vector{String},
#                                    results::Vector{InverseResult},
#                                    verifs::Vector,
#                                    filename::String="verification_summary.png")
#     ensure_plot_dir()

#     n = length(names)

#     fig = Figure(size=(900, max(300, 120 * n)))

#     ax = Axis(fig[1, 1], title="Inverse Solve Verification Summary",
#               yticks=(1:n, names),
#               xticks=(1:4, ["Converged", "Seeds ±2σ", "Gradient <5%", "Best in Nbr"]),
#               xticklabelrotation=π/6,
#               yreversed=true)

#     for (i, (res, ver)) in enumerate(zip(results, verifs))
#         checks = [res.converged, ver.target_within_2σ, ver.deriv_ok, ver.sol_is_best]
#         for (j, pass) in enumerate(checks)
#             color = pass ? :green : :red
#             marker = pass ? :circle : :x
#             scatter!(ax, [j], [i], color=color, markersize=20, marker=marker)
#         end
#     end

#     # Add residual text
#     for (i, res) in enumerate(results)
#         text!(ax, 4.5, Float64(i),
#               text="|res|=$(@sprintf("%.2e", res.residual))",
#               fontsize=10, align=(:left, :center))
#     end

#     filepath = joinpath(PLOT_DIR, filename)
#     save(filepath, fig)
#     println("  Saved: $filepath")
#     return fig
# end

"""
    Inverse solver: hand-written gradient descent with backtracking line search.

    Minimises L(x̃) = Σᵢ ((fᵢ(x) - tᵢ) / tᵢ)² in normalized coordinates
    x̃ = x / x₀, using exact Jacobian from Enzyme AD.

    Works for 1 to N parameters and 1 to M observables simultaneously.

# Examples:
    # 1 param, 1 observable
    result = inverse_solve([:voltage], [:std], [5.6], cfg, params)

    # 2 params, 2 observables
    result = inverse_solve([:voltage, :peak_current], [:std, :mean], [5.6, 0.0], cfg, params)
"""

using Printf

# =============================================================================
# RESULT
# =============================================================================

struct InverseResult
    converged::Bool
    input_params::Vector{Symbol}
    dist_params::Vector{Symbol}
    targets::Vector{Float64}
    solved_params::Vector{Float64}
    achieved_values::Vector{Float64}
    residuals::Vector{Float64}
    iterations::Int
    loss_history::Vector{Float64}
end

function Base.show(io::IO, r::InverseResult)
    status = r.converged ? "✓ CONVERGED" : "✗ NOT CONVERGED"
    println(io, "InverseResult: $status  ($( r.iterations) iterations)")
    for (i, ip) in enumerate(r.input_params)
        @printf(io, "  %s = %.6e\n", ip, r.solved_params[i])
    end
    for (i, dp) in enumerate(r.dist_params)
        @printf(io, "  %s: target=%.6e  achieved=%.6e  |res|=%.2e\n",
                dp, r.targets[i], r.achieved_values[i], r.residuals[i])
    end
end

# =============================================================================
# CORE: evaluate loss, gradient via Enzyme Jacobian
# =============================================================================

"""
    _eval_loss_and_grad(forward_fns, x_phys, x_scales, targets, t_scales,
                        cfg, input_params, z_init, ΔE_init, random_vals,
                        buffers_vec, shadow_vec)

Compute the normalised loss and its gradient in normalised coordinates.

Returns (loss, grad_tilde, values) where:
  - loss = Σᵢ ((fᵢ - tᵢ)/tᵢ)²
  - grad_tilde[j] = ∂L/∂x̃ⱼ
  - values[i] = fᵢ(x)
"""
function _eval_loss_and_grad(forward_fns::Matrix, x_phys::Vector{Float64},
                             x_scales::Vector{Float64}, targets::Vector{Float64},
                             t_scales::Vector{Float64},
                             cfg::SimulationConfig, input_params::Vector{Symbol},
                             z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                             random_vals::Vector{Float64},
                             buffers_vec::Vector{EnzymeBuffers{Float64}},
                             shadow_vec::Vector{EnzymeBuffers{Float64}})

    m = length(targets)
    k = length(x_phys)

    cfg_all = _make_cfg_with_params(cfg, input_params, x_phys)

    values = zeros(m)
    J = zeros(m, k)

    for j in 1:k
        for i in 1:m
            zero_shadow!(shadow_vec[j])
            r = Enzyme.autodiff(
                Enzyme.ForwardWithPrimal, forward_fns[i, j],
                Enzyme.Duplicated(x_phys[j], 1.0),
                Enzyme.Const(cfg_all),
                Enzyme.Const(z_init),
                Enzyme.Const(ΔE_init),
                Enzyme.Const(random_vals),
                Enzyme.Duplicated(buffers_vec[j], shadow_vec[j])
            )
            values[i] = r[2]
            J[i, j]   = r[1]
        end
    end

    # Normalised residuals
    res = (values .- targets) ./ t_scales
    loss = sum(res .^ 2)

    # Gradient in normalised coords: ∂L/∂x̃ⱼ = Σᵢ 2 rᵢ/tᵢ × J[i,j] × x_scale_j
    grad = zeros(k)
    for j in 1:k
        for i in 1:m
            grad[j] += 2.0 * res[i] / t_scales[i] * J[i, j] * x_scales[j]
        end
    end

    return loss, grad, values
end

# =============================================================================
# HELPERS
# =============================================================================

function _make_cfg_with_param(cfg::SimulationConfig, param::Symbol, value::Float64)
    E0   = param == :energy       ? value : cfg.E0_base
    V    = param == :voltage      ? value : cfg.voltage_base
    frf  = param == :rf_frequency ? value : cfg.freq_rf_base
    nb   = cfg.n_bunch
    if param == :peak_current
        β = compute_β(cfg.E0_base, cfg.mass)
        nb = peak_current_to_n_bunch(value, cfg.σ_E0 / cfg.E0_base * cfg.radius_base, β)
    end
    return SimulationConfig(E0, cfg.mass, V, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        frf, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, nb)
end

function _make_cfg_with_params(cfg::SimulationConfig, param_names, values)
    c = cfg
    for (name, val) in zip(param_names, values)
        c = _make_cfg_with_param(c, name, val)
    end
    return c
end

"""Evaluate f(x) without derivative (for line search)."""
function _eval_only(forward_fns::Matrix, x_phys::Vector{Float64},
                    cfg::SimulationConfig, input_params::Vector{Symbol},
                    targets::Vector{Float64}, t_scales::Vector{Float64},
                    z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                    random_vals::Vector{Float64}, nbins::Int, n_turns::Int)

    m = size(forward_fns, 1)
    cfg_all = _make_cfg_with_params(cfg, input_params, x_phys)
    n_particles = length(z_init)

    values = zeros(m)
    for i in 1:m
        buf = create_enzyme_buffers(n_particles, n_turns, nbins)
        values[i] = forward_fns[i, 1](x_phys[1], cfg_all, z_init, ΔE_init, random_vals, buf)
    end

    res = (values .- targets) ./ t_scales
    return sum(res .^ 2), values
end

# =============================================================================
# INVERSE SOLVE — gradient descent + backtracking line search
# =============================================================================

"""
    inverse_solve(input_params, dist_params, targets, cfg, params; kwargs...)

Find values of `input_params` such that `dist_params` match `targets`.

Uses gradient descent with backtracking line search in normalised coordinates.
The Jacobian ∂fᵢ/∂xⱼ is computed exactly via Enzyme AD.

Works for any number of inputs and outputs (1-to-1, 2-to-2, 4-to-4, etc.).

# Arguments
- `input_params::Vector{Symbol}`: e.g. `[:voltage]` or `[:voltage, :peak_current]`
- `dist_params::Vector{Symbol}`: e.g. `[:std]` or `[:std, :mean]`
- `targets::Vector{Float64}`: target value for each observable
- `cfg, params`: simulation configuration
- `seed::Int=42`: fixed random seed
- `max_iter::Int=200`: maximum gradient steps
- `tol::Float64=1e-3`: convergence on max |fᵢ - targetᵢ|
- `verbose::Bool=true`: print progress
"""
function inverse_solve(input_params::Vector{Symbol},
                       dist_params::Vector{Symbol},
                       targets::Vector{Float64},
                       cfg::SimulationConfig, params;
                       seed::Int=42, max_iter::Int=200, tol::Float64=1e-3,
                       verbose::Bool=true)

    k = length(input_params)
    m = length(dist_params)
    @assert length(targets) == m

    # Initial guess and scales
    x0 = Float64[_get_param_value(ip, cfg, params) for ip in input_params]
    x_scales = abs.(x0)
    t_scales = [abs(t) > 1e-30 ? abs(t) : 1.0 for t in targets]

    x_tilde = x0 ./ x_scales   # starts at [1, 1, ...]

    # Fixed realisation
    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
    )

    # Forward function lookup: forward_fns[i, j] = f for (dist_params[i], input_params[j])
    forward_fns = Matrix{Any}(undef, m, k)
    for i in 1:m, j in 1:k
        forward_fns[i, j] = _get_forward_fn(dist_params[i], input_params[j])
    end

    # Buffers (one per input column)
    buffers_vec = [create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins) for _ in 1:k]
    shadow_vec  = [create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins) for _ in 1:k]

    loss_history = Float64[]

    if verbose
        println("\n" * "="^70)
        @printf("INVERSE SOLVE  (%d inputs → %d outputs)\n", k, m)
        @printf("  Inputs:  %s\n", join(string.(input_params), ", "))
        @printf("  Outputs: %s\n", join(string.(dist_params), ", "))
        @printf("  Targets: %s\n", join([@sprintf("%.4e", t) for t in targets], ", "))
        println("="^70)
    end

    best_xt = copy(x_tilde)
    best_loss = Inf

    for iter in 1:max_iter
        x_phys = x_tilde .* x_scales

        loss, grad, values = _eval_loss_and_grad(
            forward_fns, x_phys, x_scales, targets, t_scales,
            cfg, input_params, z_init, ΔE_init, random_vals,
            buffers_vec, shadow_vec
        )

        push!(loss_history, loss)

        abs_res = abs.(values .- targets)
        max_res = maximum(abs_res)

        if loss < best_loss
            best_loss = loss
            best_xt .= x_tilde
        end

        if verbose && (iter <= 5 || iter % 10 == 0 || max_res < tol)
            @printf("  %4d: loss=%.4e  max|res|=%.4e  |∇|=%.4e\n",
                    iter, loss, max_res, sqrt(sum(grad .^ 2)))
        end

        if max_res < tol
            if verbose; @printf("  ✓ CONVERGED in %d iterations\n", iter); end
            return InverseResult(true, input_params, dist_params, targets,
                                 x_phys, values, abs_res, iter, loss_history)
        end

        # Gradient too small or invalid — stuck
        gnorm = sqrt(sum(grad .^ 2))
        if !isfinite(gnorm) || gnorm < 1e-15
            if verbose; println("  ✗ Gradient not usable (|∇|=$(gnorm)), stopping"); end
            break
        end

        # ── Backtracking line search ─────────────────────────────────────────
        direction = -grad ./ gnorm   # normalised descent direction
        slope = -gnorm               # directional derivative (negative)

        α = 1.0       # initial step size
        c = 1e-4      # Armijo constant
        ρ = 0.5       # shrink factor

        for _ in 1:25
            xt_trial = x_tilde .+ α .* direction
            # Clamp to positive
            xt_trial = max.(xt_trial, 0.01)

            x_trial = xt_trial .* x_scales
            loss_trial, _ = _eval_only(forward_fns, x_trial, cfg, input_params,
                                       targets, t_scales, z_init, ΔE_init, random_vals,
                                       cfg.nbins, cfg.n_turns)

            if loss_trial <= loss + c * α * slope
                x_tilde .= xt_trial
                break
            end
            α *= ρ

            if α < 1e-12
                x_tilde .= xt_trial
                break
            end
        end
    end

    # Return best seen
    x_phys = best_xt .* x_scales
    # Final evaluation at best
    _, values_final = _eval_only(forward_fns, x_phys, cfg, input_params,
                                 targets, t_scales, z_init, ΔE_init, random_vals,
                                 cfg.nbins, cfg.n_turns)
    abs_res = abs.(values_final .- targets)

    if verbose
        @printf("  ✗ NOT CONVERGED (%d iters). Best max|res|=%.3e\n",
                max_iter, maximum(abs_res))
    end

    return InverseResult(false, input_params, dist_params, targets,
                         x_phys, values_final, abs_res, max_iter, loss_history)
end

# =============================================================================
# SENSITIVITY REPORT
# =============================================================================

function sensitivity_report(cfg::SimulationConfig, params;
                            seed::Int=42,
                            dist_params::Vector{Symbol}=[:std, :mean],
                            input_params::Vector{Symbol}=[:voltage, :energy, :peak_current, :rf_frequency])

    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
    )
    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    shadow  = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

    println("\n" * "="^70)
    println("SENSITIVITY REPORT")
    println("="^70)

    results = Dict{Tuple{Symbol,Symbol}, NamedTuple}()

    for dp in dist_params
        for ip in input_params
            pval = _get_param_value(ip, cfg, params)
            deriv, output = compute_distribution_derivative(
                dp, ip, pval, cfg, z_init, ΔE_init, random_vals, buffers; shadow=shadow
            )
            norm_sens = abs(output) > 1e-30 ? deriv * pval / output : NaN
            results[(dp, ip)] = (deriv=deriv, output=output, param_value=pval,
                                 normalized_sensitivity=norm_sens)
            @printf("  d(%s)/d(%s) = %+.6e   [norm_sens = %+.4f]\n",
                    dp, ip, deriv, norm_sens)
        end
    end
    return results
end

# =============================================================================
# PLOTTING — SENSITIVITY
# =============================================================================

function plot_sensitivity(sens_results::Dict, filename::String="sensitivity_report.png")
    ensure_plot_dir()

    all_keys = collect(keys(sens_results))
    dist_params = unique([k[1] for k in all_keys])
    input_params = unique([k[2] for k in all_keys])
    sort!(dist_params, by=x->string(x))
    sort!(input_params, by=x->string(x))

    n_dp = length(dist_params)
    fig = Figure(size=(500 * n_dp, 400))

    for (col, dp) in enumerate(dist_params)
        ip_labels = String[]
        ns_vals = Float64[]
        for ip in input_params
            key = (dp, ip)
            haskey(sens_results, key) || continue
            push!(ip_labels, string(ip))
            push!(ns_vals, sens_results[key].normalized_sensitivity)
        end

        colors = [v >= 0 ? :steelblue : :coral for v in ns_vals]
        ax = Axis(fig[1, col],
                  title="Normalized Sensitivity: $(dp)",
                  xlabel="(x/f) × df/dx",
                  yticks=(1:length(ip_labels), ip_labels))
        barplot!(ax, 1:length(ip_labels), ns_vals, direction=:x, color=colors)
        vlines!(ax, [0], color=:black, linewidth=1)
    end

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# PLOTTING — FORWARD DERIVATIVES
# =============================================================================

function plot_forward_derivatives(deriv_data::Vector, filename::String="forward_derivatives.png")
    ensure_plot_dir()

    n = length(deriv_data)
    names = [d.name for d in deriv_data]
    ad_vals = [d.ad for d in deriv_data]
    fd_vals = [d.fd for d in deriv_data]
    rel_errs = [abs(d.ad - d.fd) / max(abs(d.ad), abs(d.fd)) * 100 for d in deriv_data]

    fig = Figure(size=(900, 450))

    ax1 = Axis(fig[1, 1], title="d(σ_E)/d(param): AD vs FD",
               xlabel="Parameter", ylabel="|Derivative|",
               xticks=(1:n, names), yscale=log10)
    dodge = 0.2
    barplot!(ax1, (1:n) .- dodge, abs.(ad_vals), width=0.35, color=:steelblue, label="AD (Enzyme)")
    barplot!(ax1, (1:n) .+ dodge, abs.(fd_vals), width=0.35, color=:coral, label="FD (central)")
    for i in 1:n
        sign_str = ad_vals[i] >= 0 ? "+" : "−"
        text!(ax1, Float64(i), abs(ad_vals[i]) * 2.0,
              text=sign_str, fontsize=12, align=(:center, :bottom))
    end
    axislegend(ax1, position=:rt)

    ax2 = Axis(fig[1, 2], title="Relative Error |AD − FD| / max(|AD|,|FD|)",
               xlabel="Parameter", ylabel="Relative Error (%)",
               xticks=(1:n, names), yscale=log10)
    barplot!(ax2, 1:n, rel_errs, color=:steelblue)
    hlines!(ax2, [1.0], color=:red, linewidth=1, linestyle=:dash, label="1%")
    axislegend(ax2, position=:rt)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# PLOTTING — SCALING COMPARISON (1, 2, 3, 4 params)
# =============================================================================

"""
    plot_scaling_comparison(results, filename)

Show how adding more parameters improves the total residual.

`results` is a vector of (label, InverseResult) tuples from the scaling demo.
"""
function plot_scaling_comparison(results::Vector, filename::String="inverse_scaling.png")
    ensure_plot_dir()

    n = length(results)
    labels = [r[1] for r in results]
    inv_results = [r[2] for r in results]

    fig = Figure(size=(1400, 500))

    # ── Left: total residual vs number of parameters ─────────────────────────
    ax1 = Axis(fig[1, 1],
               title="Total Residual vs Number of Parameters",
               xlabel="Number of input parameters",
               ylabel="Σ |residuals|")

    n_params = [length(r.input_params) for r in inv_results]
    tot_res  = [sum(r.residuals) for r in inv_results]

    scatterlines!(ax1, n_params, tot_res, color=:steelblue, linewidth=3, markersize=14)

    for i in 1:n
        text!(ax1, Float64(n_params[i]) + 0.08, tot_res[i],
              text=labels[i], fontsize=10, align=(:left, :center))
    end

    # ── Center: per-observable residuals stacked ─────────────────────────────
    # Find union of all dist_params
    all_dp = Symbol[]
    for r in inv_results
        for dp in r.dist_params
            dp in all_dp || push!(all_dp, dp)
        end
    end

    ax2 = Axis(fig[1, 2],
               title="Per-Observable |Residual|",
               xlabel="", ylabel="|Residual|",
               xticks=(1:n, labels))

    colors_dp = [:steelblue, :coral, :green, :purple]
    for (di, dp) in enumerate(all_dp)
        vals = Float64[]
        for r in inv_results
            idx = findfirst(==(dp), r.dist_params)
            push!(vals, idx === nothing ? NaN : r.residuals[idx])
        end
        scatter!(ax2, 1:n, vals, color=colors_dp[min(di, end)], markersize=12,
                label=string(dp))
        lines!(ax2, 1:n, vals, color=(colors_dp[min(di, end)], 0.5), linewidth=1)
    end
    axislegend(ax2, position=:rt)

    # ── Right: convergence curves ────────────────────────────────────────────
    ax3 = Axis(fig[1, 3],
               title="Loss Convergence",
               xlabel="Iteration", ylabel="Loss",
               yscale=log10)

    line_colors = [:steelblue, :coral, :green, :purple]
    for (i, r) in enumerate(inv_results)
        if !isempty(r.loss_history)
            lines!(ax3, 1:length(r.loss_history), r.loss_history,
                   color=line_colors[min(i, end)], linewidth=2, label=labels[i])
        end
    end
    axislegend(ax3, position=:rt)

    Label(fig[0, :], "Inverse Solve: Scaling with Number of Parameters",
          fontsize=16, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end