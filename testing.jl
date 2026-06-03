"""
    Minimal diagnostic: does Enzyme match converged finite differences?

    For each (stat, coord, param) combo:
      - Run FD at ε = 1e-3, 1e-4, 1e-5, 1e-6, 1e-7
      - Run Enzyme
      - Print a table so a human can see if FD converges and Enzyme matches

    Then one summary plot: FD convergence curves + Enzyme horizontal lines.
"""

using AccPhyHaissinski
using CairoMakie
using Printf
using Statistics
using Enzyme

# ─────────────────────────────────────────────────────────────────────────────

function main()
    ensure_plot_dir()
    params = setup_params()

    n_particles = 100000
    n_turns     = 1000
    nbins       = 256

    cfg = SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
        n_turns, true, true, true, true, true, params.σ_E0, n_particles, nbins,
        params.Rs, params.Qr, params.freq_res
    )

    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 42)
    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

    rel_epsilons = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]

    all_stats  = [:mean, :std, :skewness, :kurtosis]
    all_coords = [:z, :ΔE]
    param_type = :voltage
    param_value = cfg.voltage_base

    println("="^90)
    println("ENZYME vs FINITE DIFFERENCE — RAW DIAGNOSTIC")
    println("="^90)
    @printf("  param = voltage = %.2e\n", param_value)
    @printf("  n_particles=%d  n_turns=%d  seed=42\n\n", n_particles, n_turns)

    # Storage for summary plot
    all_results = []

    for coord in all_coords
        for stat in all_stats
            # ── Enzyme derivative ────────────────────────────────────────
            primal, enz_deriv = compute_enzyme_derivative_stat(
                param_type, param_value, cfg,
                z_init, ΔE_init, random_vals, buffers,
                stat, coord)

            # ── FD at multiple step sizes ────────────────────────────────
            fd_derivs = Float64[]
            for rε in rel_epsilons
                fd = finite_diff_derivative_stat(
                    param_type, param_value, cfg,
                    z_init, ΔE_init, random_vals, buffers,
                    stat, coord; rel_ε=rε)
                push!(fd_derivs, fd)
            end

            # ── Print table ──────────────────────────────────────────────
            println("─"^90)
            @printf("  %s(%s)   primal = %+.6e\n", stat, coord, primal)
            println("─"^90)
            @printf("  %-12s  %+16s\n", "Method", "Derivative")
            println("  ", "─"^30)
            @printf("  %-12s  %+16.8e\n", "Enzyme", enz_deriv)
            println("  ", "─"^30)
            for (i, rε) in enumerate(rel_epsilons)
                label = @sprintf("FD ε=%.0e", rε)
                @printf("  %-12s  %+16.8e\n", label, fd_derivs[i])
            end
            println()

            push!(all_results, (stat=stat, coord=coord, primal=primal,
                                enz=enz_deriv, fd=fd_derivs, eps=rel_epsilons))
        end
    end

    # ═════════════════════════════════════════════════════════════════════════
    # Summary plot: one subplot per stat×coord
    # Each shows FD vs ε (should plateau) and Enzyme as horizontal line
    # ═════════════════════════════════════════════════════════════════════════

    n_combos = length(all_results)
    ncols = 4
    nrows = div(n_combos + ncols - 1, ncols)

    fig = Figure(size=(1600, 400 * nrows + 80))
    Label(fig[0, :], "FD Convergence + Enzyme (d/dVoltage, single seed)",
          fontsize=20, font=:bold)

    for (idx, r) in enumerate(all_results)
        row = div(idx - 1, ncols) + 1
        col = mod(idx - 1, ncols) + 1

        ax = Axis(fig[row, col],
            title="$(r.stat)($(r.coord))",
            xlabel="rel ε", ylabel="derivative",
            xscale=log10, titlesize=14)

        # FD points
        scatterlines!(ax, r.eps, r.fd, color=:coral, markersize=10,
                       linewidth=2, label="FD")

        # Enzyme horizontal line
        hlines!(ax, [r.enz], color=:steelblue, linewidth=2.5,
                linestyle=:dash, label="Enzyme")

        axislegend(ax, position=:rt, labelsize=11)
    end

    filepath = joinpath(PLOT_DIR, "stat_derivatives_diagnostic.png")
    save(filepath, fig, px_per_unit=3)
    println("Saved: $filepath")

    println("\n" * "="^90)
    println("DONE")
    println("="^90)
end

main()