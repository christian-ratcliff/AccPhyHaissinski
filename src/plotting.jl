"""
    All plotting functions for diagnostics, validation, convergence, scaling, and timing.
"""

# =============================================================================
# SANITY CHECK PLOT
# =============================================================================

function plot_sanity_check(cfg::SimulationConfig, params, filename::String)
    ensure_plot_dir()

    diag = run_with_diagnostics(cfg, params, 42)

    fig = Figure(size=(1400, 600))

    z_start_norm = diag.z_start ./ diag.σ_z0
    z_end_norm = diag.z_end ./ diag.σ_z0
    ΔE_start_norm = diag.ΔE_start ./ diag.σ_E0
    ΔE_end_norm = diag.ΔE_end ./ diag.σ_E0

    ax1 = Axis(fig[1, 1], title="Longitudinal Position Distribution",
            xlabel="z / σ_z₀", ylabel="Count", titlesize=16)
    hist!(ax1, z_start_norm, bins=50, color=(:steelblue, 0.5),
        label="Initial (σ=$(@sprintf("%.3f", diag.σ_z_start/diag.σ_z0))σ₀)")
    hist!(ax1, z_end_norm, bins=50, color=(:coral, 0.5),
        label="Final (σ=$(@sprintf("%.3f", diag.σ_z_end/diag.σ_z0))σ₀)")
    axislegend(ax1, position=:rt)

    ax2 = Axis(fig[1, 2], title="Energy Deviation Distribution",
            xlabel="ΔE / σ_E₀", ylabel="Count", titlesize=16)
    hist!(ax2, ΔE_start_norm, bins=50, color=(:steelblue, 0.5),
        label="Initial (σ=$(@sprintf("%.3f", diag.σ_E_start/diag.σ_E0))σ₀)")
    hist!(ax2, ΔE_end_norm, bins=50, color=(:coral, 0.5),
        label="Final (σ=$(@sprintf("%.3f", diag.σ_E_end/diag.σ_E0))σ₀)")
    axislegend(ax2, position=:rt)

    ax3 = Axis(fig[1, 3], title="Phase Space (z, ΔE)",
            xlabel="z / σ_z₀", ylabel="ΔE / σ_E₀", titlesize=16)
    n_plot = min(500, length(z_start_norm))
    scatter!(ax3, z_start_norm[1:n_plot], ΔE_start_norm[1:n_plot],
            color=(:steelblue, 0.3), markersize=4, label="Initial")
    scatter!(ax3, z_end_norm[1:n_plot], ΔE_end_norm[1:n_plot],
            color=(:coral, 0.3), markersize=4, label="Final")
    axislegend(ax3, position=:rt)

    Label(fig[0, :], "Sanity Check: Phase Space Evolution ($(cfg.n_turns) turns, $(cfg.n_particles) particles)",
        fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")

    println("\n  Phase Space Diagnostics:")
    println("    Initial: σ_z = $(@sprintf("%.4f", diag.σ_z_start*1e3)) mm, σ_E = $(@sprintf("%.4f", diag.σ_E_start/1e6)) MeV")
    println("    Final:   σ_z = $(@sprintf("%.4f", diag.σ_z_end*1e3)) mm, σ_E = $(@sprintf("%.4f", diag.σ_E_end/1e6)) MeV")
    println("    Change:  σ_z: $(@sprintf("%+.1f", (diag.σ_z_end/diag.σ_z_start - 1)*100))%, σ_E: $(@sprintf("%+.1f", (diag.σ_E_end/diag.σ_E_start - 1)*100))%")

    return fig, diag
end

# =============================================================================
# STEP SIZE STUDY PLOT
# =============================================================================

function plot_step_size_study(results_voltage, results_energy, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(600, 450))

    ax = Axis(fig[1, 1], title="Finite Difference Error vs Step Size",
            xlabel="Relative Step Size", ylabel="|FD - Enzyme|",
            xscale=log10, yscale=log10, titlesize=16)
    scatter!(ax, results_voltage.rel_epsilons, results_voltage.errors .+ 1e-20,
            color=:steelblue, markersize=10, label="Voltage")
    lines!(ax, results_voltage.rel_epsilons, results_voltage.errors .+ 1e-20,
        color=:steelblue, linewidth=2)
    scatter!(ax, results_energy.rel_epsilons, results_energy.errors .+ 1e-20,
            color=:darkgreen, markersize=10, label="Energy")
    lines!(ax, results_energy.rel_epsilons, results_energy.errors .+ 1e-20,
        color=:darkgreen, linewidth=2)
    axislegend(ax, position=:lt)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# TIMING STUDY PLOT
# =============================================================================

function plot_timing_study(timing_voltage, timing_energy, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1000, 500))

    ax1 = Axis(fig[1, 1], title="Timing Comparison: Voltage",
            xlabel="Method", ylabel="Time (seconds)",
            xticks=(1:3, ["Forward", "Enzyme AD", "Finite Diff"]),
            titlesize=16)

    means_v = [timing_voltage.forward_mean, timing_voltage.enzyme_mean, timing_voltage.fd_mean]
    stds_v = [timing_voltage.forward_std, timing_voltage.enzyme_std, timing_voltage.fd_std]
    barplot!(ax1, 1:3, means_v, color=[:gray, :steelblue, :coral])
    errorbars!(ax1, 1:3, means_v, stds_v, color=:black, whiskerwidth=10)

    speedup_v = timing_voltage.fd_mean / timing_voltage.enzyme_mean
    if speedup_v >= 1.0
        text!(ax1, 2.5, maximum(means_v) * 0.9,
            text="Enzyme $(round(speedup_v, digits=2))x faster", fontsize=12)
    else
        text!(ax1, 2.5, maximum(means_v) * 0.9,
            text="FD $(round(1/speedup_v, digits=2))x faster", fontsize=12)
    end

    ax2 = Axis(fig[1, 2], title="Timing Comparison: Energy",
            xlabel="Method", ylabel="Time (seconds)",
            xticks=(1:3, ["Forward", "Enzyme AD", "Finite Diff"]),
            titlesize=16)

    means_e = [timing_energy.forward_mean, timing_energy.enzyme_mean, timing_energy.fd_mean]
    stds_e = [timing_energy.forward_std, timing_energy.enzyme_std, timing_energy.fd_std]
    barplot!(ax2, 1:3, means_e, color=[:gray, :darkgreen, :coral])
    errorbars!(ax2, 1:3, means_e, stds_e, color=:black, whiskerwidth=10)

    speedup_e = timing_energy.fd_mean / timing_energy.enzyme_mean
    if speedup_e >= 1.0
        text!(ax2, 2.5, maximum(means_e) * 0.9,
            text="Enzyme $(round(speedup_e, digits=2))x faster", fontsize=12)
    else
        text!(ax2, 2.5, maximum(means_e) * 0.9,
            text="FD $(round(1/speedup_e, digits=2))x faster", fontsize=12)
    end

    Label(fig[0, :], "Timing: Enzyme AD vs Finite Difference", fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")

    return fig
end

# =============================================================================
# SCALING STUDY PLOTS
# =============================================================================

function plot_scaling_study(scaling_particles, scaling_turns, param_type::Symbol, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1000, 450))

    particle_counts = sort(collect(keys(scaling_particles)))
    enzyme_times_p = [scaling_particles[n].enzyme_time for n in particle_counts]

    ax1 = Axis(fig[1, 1], title="Scaling with Particle Count (Enzyme)",
            xlabel="Number of Particles", ylabel="Time (seconds)",
            xscale=log10, yscale=log10, titlesize=16)
    scatter!(ax1, particle_counts, enzyme_times_p, color=:steelblue, markersize=12)
    lines!(ax1, particle_counts, enzyme_times_p, color=:steelblue, linewidth=2)

    log_p = log10.(particle_counts)
    log_t = log10.(enzyme_times_p)
    slope_p = (log_t[end] - log_t[1]) / (log_p[end] - log_p[1])
    text!(ax1, particle_counts[2], enzyme_times_p[end] * 0.3,
          text="Scaling: O(n^$(round(slope_p, digits=2)))", fontsize=12)

    turn_counts = sort(collect(keys(scaling_turns)))
    enzyme_times_t = [scaling_turns[n].enzyme_time for n in turn_counts]

    ax2 = Axis(fig[1, 2], title="Scaling with Turn Count (Enzyme)",
            xlabel="Number of Turns", ylabel="Time (seconds)",
            xscale=log10, yscale=log10, titlesize=16)
    scatter!(ax2, turn_counts, enzyme_times_t, color=:darkgreen, markersize=12)
    lines!(ax2, turn_counts, enzyme_times_t, color=:darkgreen, linewidth=2)

    log_t_count = log10.(turn_counts)
    log_t_time = log10.(enzyme_times_t)
    slope_t = (log_t_time[end] - log_t_time[1]) / (log_t_count[end] - log_t_count[1])
    text!(ax2, turn_counts[2], enzyme_times_t[end] * 0.3,
          text="Scaling: O(n^$(round(slope_t, digits=2)))", fontsize=12)

    Label(fig[0, :], "Enzyme AD Scaling Study: $param_type", fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

function plot_scaling_resources(scaling_particles, scaling_turns, param_type::Symbol, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1200, 800))

    get_data(dict, key) = [dict[k][key] for k in sort(collect(keys(dict)))]
    p_counts = sort(collect(keys(scaling_particles)))
    t_counts = sort(collect(keys(scaling_turns)))

    ax1 = Axis(fig[1, 1], title="Memory Usage vs Particles",
            xlabel="Particles", ylabel="Memory (MB)", xscale=log10, yscale=log10)
    enzyme_mem_p = get_data(scaling_particles, :enzyme_mem) ./ 1024^2
    scatterlines!(ax1, p_counts, enzyme_mem_p,
                label="Enzyme", color=:steelblue, linewidth=3, markersize=12)

    ax2 = Axis(fig[1, 2], title="Allocations vs Particles",
            xlabel="Particles", ylabel="Allocations (Count)", xscale=log10, yscale=log10)
    enzyme_allocs_p = get_data(scaling_particles, :enzyme_allocs)
    scatterlines!(ax2, p_counts, enzyme_allocs_p,
                label="Enzyme", color=:steelblue, linewidth=3, markersize=12)

    ax3 = Axis(fig[2, 1], title="Memory Usage vs Turns",
            xlabel="Turns", ylabel="Memory (MB)", xscale=log10, yscale=log10,
            titlesize=18)
    enzyme_mem_t = get_data(scaling_turns, :enzyme_mem) ./ 1024^2
    scatterlines!(ax3, t_counts, enzyme_mem_t,
                label="Enzyme", color=:darkgreen, linewidth=3, markersize=12)

    log_turns = log10.(t_counts)
    log_mem = log10.(enzyme_mem_t)
    mem_slope = (log_mem[end] - log_mem[1]) / (log_turns[end] - log_turns[1])

    if mem_slope < 0.1
        text!(ax3, t_counts[2], enzyme_mem_t[end] * 2.0,
              text="✓ FLAT (slope ≈ $(round(mem_slope, digits=2)))",
              fontsize=14, color=:green, font=:bold)
    else
        text!(ax3, t_counts[2], enzyme_mem_t[end] * 2.0,
              text="⚠ GROWING (slope = $(round(mem_slope, digits=2)))",
              fontsize=14, color=:red, font=:bold)
    end

    ax4 = Axis(fig[2, 2], title="Allocations vs Turns",
            xlabel="Turns", ylabel="Allocations (Count)", xscale=log10, yscale=log10)
    enzyme_allocs_t = get_data(scaling_turns, :enzyme_allocs)
    scatterlines!(ax4, t_counts, enzyme_allocs_t,
                label="Enzyme", color=:darkgreen, linewidth=3, markersize=12)

    log_allocs = log10.(enzyme_allocs_t)
    alloc_slope = (log_allocs[end] - log_allocs[1]) / (log_turns[end] - log_turns[1])

    if alloc_slope < 0.1
        text!(ax4, t_counts[2], enzyme_allocs_t[end] * 2.0,
              text="✓ CONSTANT (slope ≈ $(round(alloc_slope, digits=2)))",
              fontsize=14, color=:green, font=:bold)
    else
        text!(ax4, t_counts[2], enzyme_allocs_t[end] * 2.0,
              text="⚠ GROWING (slope = $(round(alloc_slope, digits=2)))",
              fontsize=14, color=:red, font=:bold)
    end

    Label(fig[0, :], "Enzyme Resource Scaling: $param_type", fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved Resource Plot: $filepath")

    return fig
end

# =============================================================================
# CONVERGENCE PLOTS 
# =============================================================================

function plot_convergence(results::Dict{Int, NamedTuple}, param_type::Symbol, filename::String)
    ensure_plot_dir()

    sample_counts = sort(collect(keys(results)))

    primal_means = [results[n].primal_mean for n in sample_counts]
    primal_sems = [results[n].primal_sem for n in sample_counts]
    enzyme_means = [results[n].enzyme_mean for n in sample_counts]
    enzyme_sems = [results[n].enzyme_sem for n in sample_counts]
    fd_means = [results[n].fd_mean for n in sample_counts]
    fd_sems = [results[n].fd_sem for n in sample_counts]

    fig = Figure(size=(1400, 500))

    ax1 = Axis(fig[1, 1], title="Primal (σ_E) Convergence",
            xlabel="Number of Samples", ylabel="σ_E (MeV)", titlesize=16)
    scatter!(ax1, sample_counts, primal_means, color=:steelblue, markersize=10)
    errorbars!(ax1, sample_counts, primal_means, primal_sems, color=:steelblue, whiskerwidth=8)
    lines!(ax1, sample_counts, primal_means, color=:steelblue, linewidth=1)
    hlines!(ax1, [primal_means[end]], color=:red, linestyle=:dash,
            label="Final: $(@sprintf("%.4f", primal_means[end]))")
    axislegend(ax1, position=:rt)

    ax2 = Axis(fig[1, 2], title="Derivative: Enzyme vs Finite Difference",
            xlabel="Number of Samples", ylabel="dσ_E/d$(param_type)", titlesize=16)
    scatter!(ax2, sample_counts, enzyme_means, color=:darkgreen, markersize=10, label="Enzyme")
    errorbars!(ax2, sample_counts, enzyme_means, enzyme_sems, color=:darkgreen, whiskerwidth=8)
    lines!(ax2, sample_counts, enzyme_means, color=:darkgreen, linewidth=1)
    scatter!(ax2, sample_counts .+ 1, fd_means, color=:darkorange, markersize=10,
            marker=:diamond, label="Finite Diff")
    errorbars!(ax2, sample_counts .+ 1, fd_means, fd_sems, color=:darkorange, whiskerwidth=8)
    lines!(ax2, sample_counts .+ 1, fd_means, color=:darkorange, linewidth=1, linestyle=:dash)
    axislegend(ax2, position=:rt)

    ax3 = Axis(fig[1, 3], title="SEM vs Sample Count (log-log)",
            xlabel="Number of Samples", ylabel="Standard Error of Mean",
            xscale=log10, yscale=log10, titlesize=16)
    scatter!(ax3, sample_counts, enzyme_sems, color=:darkgreen, markersize=10, label="Enzyme SEM")
    lines!(ax3, sample_counts, enzyme_sems, color=:darkgreen, linewidth=2)
    theoretical = enzyme_sems[1] * sqrt(sample_counts[1]) ./ sqrt.(sample_counts)
    lines!(ax3, sample_counts, theoretical, color=:gray, linestyle=:dot, linewidth=2, label="1/√n scaling")
    axislegend(ax3, position=:rt)

    Label(fig[0, :], "Convergence Analysis: $param_type", fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

function plot_enzyme_vs_fd(results::Dict{Int, NamedTuple}, param_type::Symbol, filename::String)
    ensure_plot_dir()

    max_n = maximum(keys(results))
    data = results[max_n]

    fig = Figure(size=(600, 500))

    ax1 = Axis(fig[1, 1], title="Enzyme vs Finite Difference: $param_type (n=$max_n)",
            xlabel="Finite Difference Derivative", ylabel="Enzyme Derivative", titlesize=16)
    scatter!(ax1, data.fd_derivs, data.enzyme_derivs, color=(:steelblue, 0.6), markersize=8)

    all_vals = vcat(data.fd_derivs, data.enzyme_derivs)
    min_val = minimum(all_vals)
    max_val = maximum(all_vals)
    margin = (max_val - min_val) * 0.1
    lines!(ax1, [min_val - margin, max_val + margin], [min_val - margin, max_val + margin],
        color=:red, linewidth=2, linestyle=:dash, label="y=x")

    correlation = cor(data.fd_derivs, data.enzyme_derivs)
    text!(ax1, 0.05, 0.95, text="r = $(@sprintf("%.4f", correlation))", space=:relative, fontsize=14)
    text!(ax1, 0.05, 0.88, text="Enzyme: $(@sprintf("%.2e", data.enzyme_mean))", space=:relative, fontsize=11)
    text!(ax1, 0.05, 0.81, text="FD: $(@sprintf("%.2e", data.fd_mean))", space=:relative, fontsize=11)

    axislegend(ax1, position=:rb)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# HAISSINSKI VALIDATION PLOTS
# =============================================================================

function plot_bunch_lengthening(final_zs, labels, params, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(800, 600))
    ax = Axis(fig[1, 1], title="Bunch Lengthening (Haissinski Model)", xlabel="z / σ_z0", ylabel="Density")
    colors = [:black, :blue, :red]
    for i in 1:length(final_zs)
        density!(ax, final_zs[i] ./ params.σ_z0, color=(colors[i], 0.1), strokewidth=2, strokecolor=colors[i], label=labels[i])
    end
    axislegend(ax)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

function plot_parameter_evolution(histories, labels, filename::String; exclude_3x_sigma_E::Bool=true)
    ensure_plot_dir()

    fig = Figure(size=(1000, 500))
    ax_z = Axis(fig[1, 1], title="Bunch Length Evolution", xlabel="Turn", ylabel="σ_z [m]", xscale=log10)
    ax_E = Axis(fig[1, 2], title="Energy Spread Evolution", xlabel="Turn", ylabel="σ_E [eV]", xscale=log10)

    colors = [:black, :blue, :red]
    for i in 1:length(histories)
        lines!(ax_z, histories[i].turn_idx, histories[i].sigma_z, color=colors[i], label=labels[i])

        if exclude_3x_sigma_E && labels[i] == "Wake 3x"
            continue
        end
        lines!(ax_E, histories[i].turn_idx, histories[i].sigma_E, color=colors[i], label=labels[i])
    end
    axislegend(ax_z)
    axislegend(ax_E)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

function plot_wake_diagnostics(histories, nbins, filename::String)
    ensure_plot_dir()

    h1x = histories[2]

    fig = Figure(size=(1000, 500))
    ax_wake = Axis(fig[1, 1], title="Resonator Wake Function", xlabel="Distance behind source [m]", ylabel="W(z)")
    ax_pot = Axis(fig[1, 2], title="Induced Wake Potential", xlabel="z [m]", ylabel="Potential [V]")

    relative_z = (0:nbins-1) .* (h1x.last_bin_centers[2] - h1x.last_bin_centers[1])
    lines!(ax_wake, relative_z, h1x.last_wake_func, color=:blue)
    lines!(ax_pot, h1x.last_bin_centers, h1x.last_wake_potential, color=:orange)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# MULTI-PARAMETER SCALING PLOT
# =============================================================================

function plot_multiparam_scaling(param_counts, enz_times, fd_times, filename)
    ensure_plot_dir()
    fig = Figure(size=(700, 500))
    ax = Axis(fig[1,1], title="Gradient Computation Time vs # Parameters",
            xlabel="Number of Parameters", ylabel="Time (s)",
            titlesize=16)

    scatterlines!(ax, param_counts, enz_times, label="Enzyme (Reverse Mode)",
                linewidth=3, color=:forestgreen, markersize=12)
    scatterlines!(ax, param_counts, fd_times, label="Finite Difference",
                linewidth=3, color=:firebrick, markersize=12)

    axislegend(ax, position=:lt)
    save(joinpath(PLOT_DIR, filename), fig)
    println("  Saved: $(joinpath(PLOT_DIR, filename))")
end

# =============================================================================
# AD vs FD CONVERGENCE PLOT (running mean ± SEM vs N)
# =============================================================================

"""
    plot_ad_fd_convergence(ad_std, fd_std, ad_mean, fd_mean, filename)

Plot running mean ± SEM of AD and FD derivatives as a function of the number
of samples averaged.  Shows whether both methods converge to the same value.
"""
function plot_ad_fd_convergence(ad_std, fd_std, ad_mean, fd_mean, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1400, 550))

    for (col, title, ad, fd) in [
            (1, "∂ Std(ΔE) / ∂V", ad_std, fd_std),
            (2, "∂ Mean(ΔE) / ∂V", ad_mean, fd_mean)]

        N  = length(ad)
        xs = collect(1:N)
        ad_rm, ad_sem = running_stats(ad)
        fd_rm, fd_sem = running_stats(fd)

        ax = Axis(fig[1, col],
                  title=title,
                  xlabel="Number of samples averaged",
                  ylabel="Running mean of derivative",
                  titlesize=16)

        # AD band + line
        valid = findall(x -> !isnan(x), ad_sem)
        band!(ax, xs[valid], ad_rm[valid] .- ad_sem[valid],
                             ad_rm[valid] .+ ad_sem[valid],
              color=(:blue, 0.15))
        lines!(ax, xs, ad_rm, color=:blue, linewidth=2, label="AD (Enzyme)")

        # FD band + line
        valid_fd = findall(x -> !isnan(x), fd_sem)
        band!(ax, xs[valid_fd], fd_rm[valid_fd] .- fd_sem[valid_fd],
                                fd_rm[valid_fd] .+ fd_sem[valid_fd],
              color=(:red, 0.15))
        lines!(ax, xs, fd_rm, color=:red, linewidth=2, label="FD (central)")

        axislegend(ax, position=:rt)
    end

    Label(fig[0, :],
          "Convergence: AD vs FD Running Mean ± SEM  (N=$(length(ad_std)) seeds)",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# AD vs FD CORRELATION PLOT (paired scatter per seed)
# =============================================================================

"""
    plot_ad_fd_correlation(ad_std, fd_std, ad_mean, fd_mean, filename)

Scatter plot of paired AD vs FD derivatives for each seed.
Points should cluster along y=x if per-seed derivatives agree.
"""
function plot_ad_fd_correlation(ad_std, fd_std, ad_mean, fd_mean, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1200, 550))

    for (col, title, ad, fd) in [
            (1, "Std(ΔE) w.r.t. Voltage", ad_std, fd_std),
            (2, "Mean(ΔE) w.r.t. Voltage", ad_mean, fd_mean)]

        ax = Axis(fig[1, col],
                  title=title,
                  xlabel="FD Derivative",
                  ylabel="AD Derivative",
                  aspect=1, titlesize=16)

        scatter!(ax, fd, ad, color=(:steelblue, 0.6), markersize=10)

        all_vals = vcat(ad, fd)
        lo, hi = extrema(all_vals)
        margin = (hi - lo) * 0.12
        lines!(ax, [lo - margin, hi + margin], [lo - margin, hi + margin],
              color=:red, linewidth=2, linestyle=:dash, label="y = x")

        corr = cor(ad, fd)
        text!(ax, 0.05, 0.95,
              text="ρ = $(@sprintf("%.4f", corr))\nN = $(length(ad))",
              align=(:left, :top), space=:relative, fontsize=13)

        axislegend(ax, position=:rb)
    end

    Label(fig[0, :],
          "AD vs FD Per-Seed Correlation (N=$(length(ad_std)))",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# =============================================================================
# DISTRIBUTION DERIVATIVES PLOTS (from distribution_derivatives.jl studies)
# =============================================================================

function plot_distribution_derivative_convergence(results::Dict, filename::String="distribution_derivatives_convergence.png")
    ensure_plot_dir()

    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]

    fig = Figure(size=(1600, 1200))

    row = 1
    for dist_param in dist_params
        col = 1
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]

            ax = Axis(fig[row, col],
                     title="$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))",
                     xlabel="Number of FD samples",
                     ylabel="Derivative value",
                     xscale=log10,
                     titlesize=14)

            ad_val = res.ad_derivatives[end]
            hlines!(ax, [ad_val], color=:red, linewidth=2, linestyle=:dash,
                   label="AD (deterministic)")

            n_samples = Float64.(res.n_samples)
            scatter!(ax, n_samples, res.fd_means,
                    color=:blue, markersize=10, label="FD mean")

            for i in 1:length(n_samples)
                lines!(ax, [n_samples[i], n_samples[i]],
                      [res.fd_means[i] - res.fd_stds[i], res.fd_means[i] + res.fd_stds[i]],
                      color=:blue, linewidth=2)
            end

            if !isempty(res.fd_stds)
                final_std = res.fd_stds[end]
                band!(ax, [minimum(n_samples), maximum(n_samples)],
                     fill(ad_val - 3*final_std, 2), fill(ad_val + 3*final_std, 2),
                     color=(:red, 0.1), label="±3σ band")
            end

            if row == 1 && col == 1
                axislegend(ax, position=:rb)
            end

            col += 1
        end
        row += 1
    end

    Label(fig[0, :], "Distribution Parameter Derivatives: FD Convergence to AD",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("\nDistribution derivative convergence plot saved to: $filepath")
end

function plot_distribution_derivative_errors(results::Dict, filename::String="distribution_derivatives_errors.png")
    ensure_plot_dir()

    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]

    fig = Figure(size=(1600, 1200))

    row = 1
    for dist_param in dist_params
        col = 1
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]

            rel_errors = abs.(res.ad_derivatives .- res.fd_means) ./ abs.(res.ad_derivatives) .* 100

            ax = Axis(fig[row, col],
                     title="$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))",
                     xlabel="Number of FD samples",
                     ylabel="Relative error (%)",
                     xscale=log10,
                     yscale=log10,
                     titlesize=14)

            n_samples = Float64.(res.n_samples)
            scatter!(ax, n_samples, rel_errors, color=:blue, markersize=12)
            lines!(ax, n_samples, rel_errors, color=:blue, linewidth=2)

            hlines!(ax, [1.0], color=:green, linewidth=1, linestyle=:dash, label="1%")
            hlines!(ax, [0.1], color=:orange, linewidth=1, linestyle=:dash, label="0.1%")

            if row == 1 && col == 1
                axislegend(ax, position=:rt)
            end

            col += 1
        end
        row += 1
    end

    Label(fig[0, :], "Distribution Parameter Derivatives: Relative Errors (|AD - FD_mean| / |AD|)",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("Distribution derivative error plot saved to: $filepath")
end

function plot_single_derivative_histograms(test_results, dist_param::Symbol, input_param::Symbol,
                                          filename::String="single_derivative_histograms.png")
    ensure_plot_dir()

    fig = Figure(size=(1400, 600))

    ax1 = Axis(fig[1, 1],
              title="AD Derivatives (n=$(length(test_results.ad_values)))",
              xlabel="Derivative value",
              ylabel="Count",
              titlesize=16)

    hist!(ax1, test_results.ad_values, bins=20, color=(:red, 0.6))
    vlines!(ax1, [test_results.ad_mean], color=:black, linewidth=2,
           linestyle=:dash, label="Mean")
    axislegend(ax1, position=:rt)

    ax2 = Axis(fig[1, 2],
              title="FD Derivatives (n=$(length(test_results.fd_values)))",
              xlabel="Derivative value",
              ylabel="Count",
              titlesize=16)

    hist!(ax2, test_results.fd_values, bins=30, color=(:blue, 0.6))
    vlines!(ax2, [test_results.fd_mean], color=:black, linewidth=2,
           linestyle=:dash, label="Mean")
    vlines!(ax2, [test_results.ad_mean], color=:red, linewidth=2,
           linestyle=:dot, label="AD Mean")
    axislegend(ax2, position=:rt)

    Label(fig[0, :], "Distribution of Derivative Values: $(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("\nSingle derivative histograms saved to: $filepath")
end

function plot_all_derivatives_comparison(results::Dict, filename::String="all_derivatives_comparison.png")
    ensure_plot_dir()

    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]

    fig = Figure(size=(1200, 800))

    ax = Axis(fig[1, 1],
             title="AD vs FD Derivatives (Highest Sample Count)",
             xlabel="AD Derivative",
             ylabel="FD Derivative",
             aspect=1,
             titlesize=16)

    colors_dict = Dict(
        :std => :blue,
        :mean => :green,
        :skewness => :orange,
        :kurtosis => :purple
    )

    markers_dict = Dict(
        :voltage => :circle,
        :energy => :rect
    )

    all_ad = Float64[]
    all_fd = Float64[]

    for dist_param in dist_params
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]

            idx = length(res.n_samples)
            ad_val = res.ad_derivatives[idx]
            fd_val = res.fd_means[idx]

            push!(all_ad, ad_val)
            push!(all_fd, fd_val)

            scatter!(ax, [ad_val], [fd_val],
                    color=colors_dict[dist_param],
                    marker=markers_dict[input_param],
                    markersize=15,
                    label="$(dist_param)-$(input_param)")
        end
    end

    if !isempty(all_ad)
        min_val = min(minimum(all_ad), minimum(all_fd))
        max_val = max(maximum(all_ad), maximum(all_fd))
        margin = (max_val - min_val) * 0.1

        lines!(ax, [min_val - margin, max_val + margin],
              [min_val - margin, max_val + margin],
              color=:black, linewidth=2, linestyle=:dash,
              label="Perfect agreement")
    end

    axislegend(ax, position=:lt, nbanks=2, labelsize=10)

    Label(fig[0, :], "AD vs FD: All Distribution Parameter Derivatives",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("\nAll derivatives comparison plot saved to: $filepath")
end