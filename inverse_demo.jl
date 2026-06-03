# # """
# #     Demo: forward derivatives, sensitivity, inverse solve, verification, and plots.
# # """

# # using AccPhyHaissinski
# # using Printf

# # function main()
# #     ensure_plot_dir()
# #     params = setup_params()

# #     println("\n" * "="^80)
# #     println("  PEAK CURRENT & RF FREQUENCY — DEMO")
# #     println("="^80)

# #     @printf("\n  Physics:\n")
# #     @printf("    E0 = %.2f GeV, Voltage = %.2f MV\n", params.E0/1e9, params.voltage/1e6)
# #     @printf("    σ_z0 = %.3f mm, σ_E0 = %.2f MeV\n", params.σ_z0*1e3, params.σ_E0/1e6)
# #     @printf("    I_peak = %.3e particles/s\n", params.I_peak)
# #     @printf("    f_rf = %.3f MHz\n", params.freq_rf/1e6)

# #     n_particles = 50_000
# #     n_turns     = 500
# #     nbins       = 256

# #     cfg = make_config(params;
# #         n_turns=n_turns, n_particles=n_particles, nbins=nbins, use_wakefield=true
# #     )

# #     seed = 42
# #     z_init, ΔE_init, random_vals = generate_initial_conditions(
# #         n_particles, n_turns, params.σ_z0, params.σ_E0, seed
# #     )
# #     buffers = create_enzyme_buffers(n_particles, n_turns, nbins)

# #     # ══════════════════════════════════════════════════════════════════════════
# #     # PART 1: FORWARD DERIVATIVES — collect for plotting
# #     # ══════════════════════════════════════════════════════════════════════════
# #     println("\n" * "="^80)
# #     println("PART 1: FORWARD DERIVATIVES")
# #     println("="^80)

# #     deriv_data = []
# #     for (name, sym) in [("I_peak", :peak_current), ("f_rf", :rf_frequency),
# #                         ("V", :voltage), ("E0", :energy)]
# #         pval = AccPhyHaissinski._get_param_value(sym, cfg, params)
# #         ad, value = compute_enzyme_derivative(sym, pval, cfg, z_init, ΔE_init, random_vals, buffers)
# #         fd = finite_diff_derivative(sym, pval, cfg, z_init, ΔE_init, random_vals, buffers)
# #         @printf("\n  d(σ_E)/d(%s):\n    AD: %+.6e  FD: %+.6e  |Δ|=%.2e\n", name, ad, fd, abs(ad-fd))
# #         push!(deriv_data, (name=name, ad=ad, fd=fd, value=value))
# #     end

# #     # ══════════════════════════════════════════════════════════════════════════
# #     # PART 2: SENSITIVITY REPORT
# #     # ══════════════════════════════════════════════════════════════════════════
# #     println("\n" * "="^80)
# #     println("PART 2: SENSITIVITY REPORT")
# #     println("="^80)

# #     sens = sensitivity_report(cfg, params)

# #     # ══════════════════════════════════════════════════════════════════════════
# #     # PART 3-5: INVERSE SOLVES + VERIFICATION
# #     # ══════════════════════════════════════════════════════════════════════════

# #     # Get baseline σ_E
# #     buf_bl = create_enzyme_buffers(n_particles, n_turns, nbins)
# #     baseline_σ_E = run_enzyme_forward_voltage(params.voltage, cfg, z_init, ΔE_init, random_vals, buf_bl)

# #     solve_specs = [
# #         ("voltage",       :voltage,       :std, baseline_σ_E * 1.05, "5% increase"),
# #         ("peak_current",  :peak_current,  :std, baseline_σ_E * 1.05, "5% increase"),
# #         ("rf_frequency",  :rf_frequency,  :std, baseline_σ_E * 0.98, "2% decrease"),
# #     ]

# #     inv_names   = String[]
# #     inv_results = InverseResult[]
# #     inv_verifs  = Any[]

# #     for (name, sym, dp, tgt, desc) in solve_specs
# #         println("\n" * "="^80)
# #         @printf("INVERSE SOLVE: %s → %s (%s, target = %.4f)\n", name, dp, desc, tgt)
# #         println("="^80)

# #         result = inverse_solve(sym, dp, tgt, cfg, params)
# #         verif  = verify_solution(result, cfg, params)

# #         push!(inv_names,   name)
# #         push!(inv_results, result)
# #         push!(inv_verifs,  verif)
# #     end

# #     # ══════════════════════════════════════════════════════════════════════════
# #     # PLOTS
# #     # ══════════════════════════════════════════════════════════════════════════
# #     println("\n" * "="^80)
# #     println("GENERATING PLOTS")
# #     println("="^80)

# #     # 1. Sensitivity bar chart
# #     plot_sensitivity(sens, "inverse_sensitivity.png")

# #     # 2. AD vs FD comparison
# #     plot_forward_derivatives(deriv_data, "inverse_ad_vs_fd.png")

# #     # 3. Per-solve landscape + verification
# #     for (i, (name, res, ver)) in enumerate(zip(inv_names, inv_results, inv_verifs))
# #         plot_inverse_result(res, ver, cfg, params,
# #                             "inverse_solve_$(name).png")
# #     end

# #     # 4. Summary dashboard
# #     plot_verification_summary(inv_names, inv_results, inv_verifs,
# #                               "inverse_verification_summary.png")

# #     println("\n" * "="^80)
# #     println("  DONE — plots saved to $(PLOT_DIR)/")
# #     println("="^80)

# #     return nothing
# # end

# # main()

# """
#     Demo: forward derivatives, sensitivity, and scaling comparison
#     showing how adding more parameters improves the inverse solve.
# """

# using AccPhyHaissinski
# using Printf

# function main()
#     ensure_plot_dir()
#     params = setup_params()

#     println("\n" * "="^80)
#     println("  INVERSE SOLVER SCALING DEMO")
#     println("="^80)

#     @printf("\n  Physics:\n")
#     @printf("    E0 = %.2f GeV, Voltage = %.2f MV\n", params.E0/1e9, params.voltage/1e6)
#     @printf("    σ_z0 = %.3f mm, σ_E0 = %.2f MeV\n", params.σ_z0*1e3, params.σ_E0/1e6)
#     @printf("    I_peak = %.3e particles/s\n", params.I_peak)
#     @printf("    f_rf = %.3f MHz\n", params.freq_rf/1e6)

#     n_particles = 50_000
#     n_turns     = 500
#     nbins       = 256

#     cfg = make_config(params;
#         n_turns=n_turns, n_particles=n_particles, nbins=nbins, use_wakefield=true
#     )

#     seed = 42
#     z_init, ΔE_init, random_vals = generate_initial_conditions(
#         n_particles, n_turns, params.σ_z0, params.σ_E0, seed
#     )
#     buffers = create_enzyme_buffers(n_particles, n_turns, nbins)

#     # ══════════════════════════════════════════════════════════════════════════
#     # PART 1: FORWARD DERIVATIVES
#     # ══════════════════════════════════════════════════════════════════════════
#     # println("\n" * "="^80)
#     # println("PART 1: FORWARD DERIVATIVES")
#     # println("="^80)

#     # deriv_data = []
#     # for (name, sym) in [("I_peak", :peak_current), ("f_rf", :rf_frequency),
#     #                     ("V", :voltage), ("E0", :energy)]
#     #     pval = AccPhyHaissinski._get_param_value(sym, cfg, params)
#     #     ad, value = compute_enzyme_derivative(sym, pval, cfg, z_init, ΔE_init, random_vals, buffers)
#     #     fd = finite_diff_derivative(sym, pval, cfg, z_init, ΔE_init, random_vals, buffers)
#     #     @printf("\n  d(σ_E)/d(%s):\n    AD: %+.6e  FD: %+.6e  |Δ|=%.2e\n", name, ad, fd, abs(ad-fd))
#     #     push!(deriv_data, (name=name, ad=ad, fd=fd, value=value))
#     # end

#     # # ══════════════════════════════════════════════════════════════════════════
#     # # PART 2: SENSITIVITY REPORT
#     # # ══════════════════════════════════════════════════════════════════════════
#     # println("\n" * "="^80)
#     # println("PART 2: SENSITIVITY REPORT")
#     # println("="^80)

#     # # sens = sensitivity_report(cfg, params;
#     # #     dist_params  = [:std, :mean, :skewness, :kurtosis],
#     # #     input_params = [:voltage, :energy, :peak_current, :rf_frequency]
#     # # )
#     # sens = sensitivity_report(cfg, params;
#     #     dist_params  = [:std, :mean, :skewness, :kurtosis],
#     #     input_params = [:voltage, :energy, :rf_frequency]
#     # )
#     # ══════════════════════════════════════════════════════════════════════════
#     # PART 3: COMPUTE BASELINES
#     # ══════════════════════════════════════════════════════════════════════════
#     println("\n" * "="^80)
#     println("PART 3: BASELINE & TARGET")
#     println("="^80)

#     # Get baseline σ_E
#     buf_b = create_enzyme_buffers(n_particles, n_turns, nbins)
#     baseline_std = run_enzyme_forward_voltage(params.voltage, cfg, z_init, ΔE_init, random_vals, buf_b)

#     @printf("\n  Baseline σ_E = %.6f MeV\n", baseline_std)

#     # Target: 3% increase in energy spread
#     target_std = baseline_std * 1.03

#     @printf("\n  Target: σ_E = %.6f MeV  (%.1f%% change from baseline)\n",
#             target_std, (target_std/baseline_std - 1)*100)

#     # ══════════════════════════════════════════════════════════════════════════
#     # PART 4: SCALING COMPARISON — 1, 2, 3, 4 input parameters → same target σ_E
#     # ══════════════════════════════════════════════════════════════════════════
#     println("\n" * "="^80)
#     println("PART 4: SCALING COMPARISON")
#     println("  Same target (σ_E), but with 1, 2, 3, then 4 knobs to turn")
#     println("="^80)

#     # all_inputs = [:voltage, :peak_current, :rf_frequency, :energy]
#     all_inputs = [:voltage,  :rf_frequency, :energy]

#     scaling_results = Tuple{String, InverseResult}[]

#     for k in eachindex(all_inputs)
#         ip = all_inputs[1:k]
#         label = join(string.(ip), " + ")

#         println("\n" * "─"^70)
#         @printf("  %d knob(s): %s → σ_E\n", k, label)
#         println("─"^70)

#         result = inverse_solve(ip, [:std], [target_std], cfg, params;
#                                seed=seed, max_iter=200, tol=1e-3)
#         println(result)
#         push!(scaling_results, (label, result))
#     end

#     # ══════════════════════════════════════════════════════════════════════════
#     # PART 5: SUMMARY TABLE
#     # ══════════════════════════════════════════════════════════════════════════
#     println("\n" * "="^80)
#     println("PART 5: SUMMARY")
#     println("="^80)

#     @printf("\n  %-4s  %-40s  %10s  %10s  %10s\n",
#             "k", "Input Parameters", "Converged", "Σ|res|", "Iters")
#     println("  " * "-"^80)

#     for (label, r) in scaling_results
#         tot = sum(r.residuals)
#         @printf("  %-4d  %-40s  %10s  %10.4e  %10d\n",
#                 length(r.input_params), label,
#                 r.converged ? "✓" : "✗", tot, r.iterations)
#     end

#     # ══════════════════════════════════════════════════════════════════════════
#     # PLOTS
#     # ══════════════════════════════════════════════════════════════════════════
#     println("\n" * "="^80)
#     println("GENERATING PLOTS")
#     println("="^80)

#     # plot_sensitivity(sens, "inverse_sensitivity.png")
#     # plot_forward_derivatives(deriv_data, "inverse_ad_vs_fd.png")
#     plot_scaling_comparison(scaling_results, "inverse_scaling.png")

#     println("\n" * "="^80)
#     println("  DONE — plots saved to $(PLOT_DIR)/")
#     println("="^80)

#     return nothing
# end

# main()

"""
    Comprehensive inverse solver test suite.

    Runs four independent test suites:

    TEST 1: Scaling comparison — same σ_E target, with 1→3 knobs
    TEST 2: Perturbation sweep — different target magnitudes (1%, 3%, 5%, 10%)
    TEST 3: Multi-target solves — σ_E, σ_E+mean, σ_E+mean+skewness
    TEST 4: Convergence trajectory — detailed loss/residual history

    Peak current is excluded from the knob set per user request.
"""

using AccPhyHaissinski
using CairoMakie
using Printf

# =============================================================================
# TEST 1: Scaling — same target, more knobs
# =============================================================================

function test_scaling(cfg, params, baseline_std, target_std, seed)
    println("\n" * "="^80)
    println("TEST 1: SCALING — same σ_E target with 1, 2, 3 knobs")
    println("="^80)

    knobs = [:voltage, :rf_frequency, :energy]
    results = Tuple{String, InverseResult}[]

    for k in 1:length(knobs)
        ip = knobs[1:k]
        label = join(string.(ip), " + ")
        println("\n" * "─"^70)
        @printf("  %d knob(s): %s → σ_E = %.4f\n", k, label, target_std)
        println("─"^70)

        r = inverse_solve(ip, [:std], [target_std], cfg, params;
                          seed=seed, max_iter=150, tol=1e-3)
        println(r)
        push!(results, (label, r))
    end

    # Summary table
    println("\n  " * "─"^70)
    @printf("  %-40s  %10s  %10s  %10s\n", "Knobs", "Converged", "|res|", "Iters")
    println("  " * "─"^70)
    for (label, r) in results
        @printf("  %-40s  %10s  %10.4e  %10d\n",
                label, r.converged ? "✓" : "✗", r.residuals[1], r.iterations)
    end

    return results
end

# =============================================================================
# TEST 2: Multi-target solves
# =============================================================================

function test_multi_target(cfg, params, baseline_std, target_std, seed)
    println("\n" * "="^80)
    println("TEST 2: MULTI-TARGET — σ_E alone, then + mean, then + skewness")
    println("="^80)

    test_cases = [
        ("σ_E only",            [:std], [target_std]),
        ("σ_E + mean",          [:std, :mean], [target_std, 0.0]),
        ("σ_E + mean + skew",   [:std, :mean, :skewness], [target_std, 0.0, 0.0]),
    ]

    results = Tuple{String, InverseResult}[]
    # Use increasing knob count to keep system at-least-square
    knob_sets = [
        [:voltage],
        [:voltage, :energy],
        [:voltage, :energy, :rf_frequency],
    ]

    for ((label, dp, tgt), knobs) in zip(test_cases, knob_sets)
        println("\n" * "─"^70)
        @printf("  %s\n", label)
        @printf("  Knobs:   %s\n", join(string.(knobs), ", "))
        @printf("  Targets: %s\n", join([@sprintf("%.4e", t) for t in tgt], ", "))
        println("─"^70)

        r = inverse_solve(knobs, dp, tgt, cfg, params;
                          seed=seed, max_iter=200, tol=1e-3)
        println(r)
        push!(results, (label, r))
    end

    # Summary
    println("\n  " * "─"^70)
    @printf("  %-25s  %10s  %10s  %10s\n",
            "Case", "Converged", "Σ|res|", "Iters")
    println("  " * "─"^70)
    for (label, r) in results
        @printf("  %-25s  %10s  %10.4e  %10d\n",
                label, r.converged ? "✓" : "✗",
                sum(r.residuals), r.iterations)
    end

    return results
end

# =============================================================================
# TEST 3: Convergence trajectory
# =============================================================================

function test_convergence_trajectory(cfg, params, baseline_std, target_std, seed)
    println("\n" * "="^80)
    println("TEST 3: CONVERGENCE TRAJECTORY — detailed loss history")
    println("="^80)

    cases = [
        ("1 knob (V)",      [:voltage]),
        ("2 knobs (V+E0)",  [:voltage, :energy]),
        ("3 knobs (V+E0+f)", [:voltage, :energy, :rf_frequency]),
    ]

    results = Tuple{String, InverseResult}[]
    for (label, knobs) in cases
        println("\n" * "─"^70)
        @printf("  %s\n", label)
        println("─"^70)

        r = inverse_solve(knobs, [:std], [target_std], cfg, params;
                          seed=seed, max_iter=150, tol=1e-3, verbose=false)
        @printf("  %s  final |res|=%.4e  loss at iter 1: %.4e  →  at iter %d: %.4e\n",
                r.converged ? "✓" : "✗",
                r.residuals[1],
                r.loss_history[1],
                length(r.loss_history),
                r.loss_history[end])
        push!(results, (label, r))
    end

    return results
end

# =============================================================================
# PLOTTING
# =============================================================================

function plot_multi_target(results, filename)
    ensure_plot_dir()

    n = length(results)
    fig = Figure(size=(1200, 450))

    # Panel 1: total residual per case
    ax1 = Axis(fig[1, 1],
               title="Total Residual per Case",
               xlabel="", ylabel="Σ |residuals|",
               xticks=(1:n, [r[1] for r in results]),
               xticklabelrotation=π/8, yscale=log10)
    tot_res = [max(sum(r[2].residuals), 1e-12) for r in results]
    colors = [r[2].converged ? :steelblue : :coral for r in results]
    barplot!(ax1, 1:n, tot_res, color=colors)

    # Panel 2: per-observable residuals
    ax2 = Axis(fig[1, 2],
               title="Residual per Observable",
               xlabel="", ylabel="|residual|",
               xticks=(1:n, [r[1] for r in results]),
               xticklabelrotation=π/8, yscale=log10)
    # Gather all distinct dist_params
    all_dp = Symbol[]
    for (_, r) in results
        for dp in r.dist_params
            dp in all_dp || push!(all_dp, dp)
        end
    end
    markers = [:circle, :rect, :diamond, :utriangle]
    colors_dp = [:steelblue, :coral, :green, :purple]
    for (di, dp) in enumerate(all_dp)
        vals = Float64[]
        for (_, r) in results
            idx = findfirst(==(dp), r.dist_params)
            push!(vals, idx === nothing ? NaN : max(r.residuals[idx], 1e-12))
        end
        scatter!(ax2, 1:n, vals,
                 color=colors_dp[mod1(di, end)],
                 marker=markers[mod1(di, end)],
                 markersize=14, label=string(dp))
    end
    axislegend(ax2, position=:rt)

    Label(fig[0, :], "Test 2: Multi-Target Inverse Solves", fontsize=16, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

function plot_convergence_trajectory(results, filename)
    ensure_plot_dir()

    fig = Figure(size=(1000, 500))

    ax = Axis(fig[1, 1],
              title="Loss Trajectory",
              xlabel="Iteration", ylabel="Loss",
              yscale=log10)

    colors = [:steelblue, :coral, :green]
    for (i, (label, r)) in enumerate(results)
        lh = max.(r.loss_history, 1e-16)  # clamp for log scale
        lines!(ax, 1:length(lh), lh,
               color=colors[mod1(i, end)], linewidth=2.5, label=label)
        # Mark final point
        scatter!(ax, [length(lh)], [lh[end]],
                 color=colors[mod1(i, end)], markersize=12, marker=:star5)
    end
    axislegend(ax, position=:rt)

    Label(fig[0, :], "Test 3: Convergence Trajectories", fontsize=16, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# MAIN
# =============================================================================

function main()
    ensure_plot_dir()
    params = setup_params()

    println("\n" * "="^80)
    println("  COMPREHENSIVE INVERSE SOLVER TEST SUITE")
    println("="^80)

    @printf("\n  Physics:\n")
    @printf("    E0 = %.2f GeV, Voltage = %.2f MV\n", params.E0/1e9, params.voltage/1e6)
    @printf("    σ_z0 = %.3f mm, σ_E0 = %.2f MeV\n", params.σ_z0*1e3, params.σ_E0/1e6)
    @printf("    f_rf = %.3f MHz\n", params.freq_rf/1e6)

    n_particles = 50_000
    n_turns     = 500
    nbins       = 256

    cfg = make_config(params;
        n_turns=n_turns, n_particles=n_particles, nbins=nbins, use_wakefield=true
    )

    seed = 42
    z_init, ΔE_init, random_vals = generate_initial_conditions(
        n_particles, n_turns, params.σ_z0, params.σ_E0, seed
    )
    buffers = create_enzyme_buffers(n_particles, n_turns, nbins)

    # ── Forward derivatives (sanity) ─────────────────────────────────────────
    println("\n" * "="^80)
    println("FORWARD DERIVATIVES (sanity check)")
    println("="^80)

    deriv_data = []
    for (name, sym) in [("f_rf", :rf_frequency), ("V", :voltage), ("E0", :energy)]
        pval = AccPhyHaissinski._get_param_value(sym, cfg, params)
        ad, value = compute_enzyme_derivative(sym, pval, cfg, z_init, ΔE_init, random_vals, buffers)
        fd = finite_diff_derivative(sym, pval, cfg, z_init, ΔE_init, random_vals, buffers)
        @printf("\n  d(σ_E)/d(%s):\n    AD: %+.6e  FD: %+.6e  |Δ|=%.2e\n", name, ad, fd, abs(ad-fd))
        push!(deriv_data, (name=name, ad=ad, fd=fd, value=value))
    end

    # ── Sensitivity ──────────────────────────────────────────────────────────
    println("\n" * "="^80)
    println("SENSITIVITY REPORT")
    println("="^80)

    sens = sensitivity_report(cfg, params;
        dist_params  = [:std, :mean, :skewness],
        input_params = [:voltage, :energy, :rf_frequency]
    )

    # ── Baseline ─────────────────────────────────────────────────────────────
    buf_b = create_enzyme_buffers(n_particles, n_turns, nbins)
    baseline_std = run_enzyme_forward_voltage(params.voltage, cfg, z_init, ΔE_init, random_vals, buf_b)
    @printf("\n  Baseline σ_E = %.6f MeV\n", baseline_std)

    target_std = baseline_std * 1.03   # used for tests 1, 2, 3

    # ── Run test suites ──────────────────────────────────────────────────────
    scaling_res = test_scaling(cfg, params, baseline_std, target_std, seed)
    multi_res   = test_multi_target(cfg, params, baseline_std, target_std, seed)
    conv_res    = test_convergence_trajectory(cfg, params, baseline_std, target_std, seed)

    # ── Plots ────────────────────────────────────────────────────────────────
    println("\n" * "="^80)
    println("GENERATING PLOTS")
    println("="^80)

    plot_sensitivity(sens, "inverse_sensitivity.png")
    plot_forward_derivatives(deriv_data, "inverse_ad_vs_fd.png")
    plot_scaling_comparison(scaling_res, "test1_scaling.png")
    plot_multi_target(multi_res, "test2_multi_target.png")
    plot_convergence_trajectory(conv_res, "test3_convergence_trajectory.png")

    # ── Final summary ────────────────────────────────────────────────────────
    println("\n" * "="^80)
    println("FINAL SUMMARY")
    println("="^80)

    n_tests = length(scaling_res) + length(multi_res) + length(conv_res)
    n_converged = count(r[2].converged for r in scaling_res) +
                  count(r[2].converged for r in multi_res)   +
                  count(r[2].converged for r in conv_res)

    @printf("  Total tests:     %d\n", n_tests)
    @printf("  Converged:       %d\n", n_converged)
    @printf("  Convergence rate: %.1f%%\n", 100 * n_converged / n_tests)

    println("\n" * "="^80)
    println("  DONE — plots saved to $(PLOT_DIR)/")
    println("="^80)

    return nothing
end

main()