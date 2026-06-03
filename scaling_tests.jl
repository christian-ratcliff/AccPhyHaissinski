
using AccPhyHaissinski 
using Printf
function main()

    ensure_plot_dir()
    params = setup_params()

    println("\nPhysics Parameters:")
    @printf("  E0 = %.2f GeV, Voltage = %.2f MV\n", params.E0/1e9, params.voltage/1e6)
    @printf("  σ_E0 = %.2f MeV, σ_z0 = %.3f mm\n", params.σ_E0/1e6, params.σ_z0*1e3)

    # ── Simulation settings ───────────────────────────────────────────────────
    n_particles = 100000
    n_turns     = 5000
    nbins       = 256
    use_wakefield = true
    sample_counts = [10, 50, 100, 250, 500]

    println("\nSimulation Settings:")
    println("  n_particles = $n_particles")
    println("  n_turns = $n_turns")
    println("  nbins = $nbins")
    println("  use_wakefield = $use_wakefield")
    println("  sample_counts = $sample_counts")

    cfg = SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
        n_turns, use_wakefield, true, true, true, true, params.σ_E0, n_particles, nbins,
        params.Rs, params.Qr, params.freq_res
    )

    # ══════════════════════════════════════════════════════════════════════════
    # PART A: HAISSINSKI VALIDATION PLOTS
    # ══════════════════════════════════════════════════════════════════════════
    println("\n" * "="^80)
    println("PART A: HAISSINSKI VALIDATION")
    println("="^80)

    histories, final_zs, labels, nbins_val = run_haissinski_validation(params, n_particles, 10000, nbins)

    plot_bunch_lengthening(final_zs, labels, params, "bunch_lengthening_new_version.png")
    plot_parameter_evolution(histories, labels, "parameter_evolution_new_version.png"; exclude_3x_sigma_E=true)
    plot_wake_diagnostics(histories, nbins_val, "wake_diagnostics_new_version.png")

    # ══════════════════════════════════════════════════════════════════════════
    # PART B: SANITY CHECK (uncomment to enable)
    # ══════════════════════════════════════════════════════════════════════════
    println("\n" * "="^80)
    println("PART B: SANITY CHECK - Phase Space Evolution")
    println("="^80)
    plot_sanity_check(cfg, params, "sanity_check_new_version.png")

    # ══════════════════════════════════════════════════════════════════════════
    # PART C: STEP SIZE TUNING STUDY (uncomment to enable)
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART C: STEP SIZE TUNING STUDY")
    # println("="^80)
    #
    # step_results_voltage = run_step_size_study(:voltage, cfg, params, 42)
    # step_results_energy = run_step_size_study(:energy, cfg, params, 42)
    # plot_step_size_study(step_results_voltage, step_results_energy, "step_size_study.png")
    #
    # println("\n  Voltage - optimal step sizes (lowest error):")
    # min_idx_v = argmin(step_results_voltage.errors)
    # @printf("    Best rel_ε = %.0e, error = %.2e\n",
    #         step_results_voltage.rel_epsilons[min_idx_v], step_results_voltage.errors[min_idx_v])
    #
    # println("\n  Energy - optimal step sizes (lowest error):")
    # min_idx_e = argmin(step_results_energy.errors)
    # @printf("    Best rel_ε = %.0e, error = %.2e\n",
    #         step_results_energy.rel_epsilons[min_idx_e], step_results_energy.errors[min_idx_e])

    # ══════════════════════════════════════════════════════════════════════════
    # PART D: TIMING STUDY (uncomment to enable)
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART D: TIMING STUDY")
    # println("="^80)
    #
    # timing_voltage = run_timing_study(:voltage, cfg, params)
    # timing_energy = run_timing_study(:energy, cfg, params)
    # plot_timing_study(timing_voltage, timing_energy, "timing_study.png")
    #
    # println("\n  Voltage timing:")
    # @printf("    Forward: %.3f ± %.3f s\n", timing_voltage.forward_mean, timing_voltage.forward_std)
    # @printf("    Enzyme:  %.3f ± %.3f s\n", timing_voltage.enzyme_mean, timing_voltage.enzyme_std)
    # @printf("    FD:      %.3f ± %.3f s\n", timing_voltage.fd_mean, timing_voltage.fd_std)
    # @printf("    Speedup: %.2fx\n", timing_voltage.fd_mean / timing_voltage.enzyme_mean)
    #
    # println("\n  Energy timing:")
    # @printf("    Forward: %.3f ± %.3f s\n", timing_energy.forward_mean, timing_energy.forward_std)
    # @printf("    Enzyme:  %.3f ± %.3f s\n", timing_energy.enzyme_mean, timing_energy.enzyme_std)
    # @printf("    FD:      %.3f ± %.3f s\n", timing_energy.fd_mean, timing_energy.fd_std)
    # @printf("    Speedup: %.2fx\n", timing_energy.fd_mean / timing_energy.enzyme_mean)

    # ══════════════════════════════════════════════════════════════════════════
    # PART E: SCALING STUDY (ENZYME ONLY)
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART E: SCALING STUDY - ENZYME ONLY")
    # println("="^80)

    # cfg_scaling = SimulationConfig(
    #     params.E0, params.mass, params.voltage, params.harmonic,
    #     params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
    #     n_turns, use_wakefield, true, true, true, true, params.σ_E0, n_particles, nbins,
    #     params.Rs, params.Qr, params.freq_res
    # )

    # particle_counts = [10000, 50000, 75000, 100000]
    # turn_counts = [500, 1000, 2000, 5000]

    # println("\n--- VOLTAGE ---")
    # scaling_particles_v = run_scaling_study_particles(:voltage, particle_counts, cfg_scaling, params)
    # scaling_turns_v = run_scaling_study_turns(:voltage, turn_counts, cfg_scaling, params)
    # plot_scaling_study(scaling_particles_v, scaling_turns_v, :voltage, "scaling_study_voltage.png")
    # plot_scaling_resources(scaling_particles_v, scaling_turns_v, :voltage, "resource_scaling_voltage.png")

    # println("\n--- ENERGY ---")
    # scaling_particles_e = run_scaling_study_particles(:energy, particle_counts, cfg_scaling, params)
    # scaling_turns_e = run_scaling_study_turns(:energy, turn_counts, cfg_scaling, params)
    # plot_scaling_study(scaling_particles_e, scaling_turns_e, :energy, "scaling_study_energy.png")
    # plot_scaling_resources(scaling_particles_e, scaling_turns_e, :energy, "resource_scaling_energy.png")

    # ══════════════════════════════════════════════════════════════════════════
    # PART F: CONVERGENCE STUDY (uncomment to enable)
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART F: CONVERGENCE STUDY - VOLTAGE")
    # println("="^80)
    #
    # results_voltage = run_convergence_study(:voltage, sample_counts, cfg, params)
    # plot_convergence(results_voltage, :voltage, "convergence_voltage.png")
    # plot_enzyme_vs_fd(results_voltage, :voltage, "enzyme_vs_fd_voltage.png")
    # print_final_statistics(results_voltage, :voltage)
    #
    # println("\n" * "="^80)
    # println("PART G: CONVERGENCE STUDY - ENERGY")
    # println("="^80)
    #
    # results_energy = run_convergence_study(:energy, sample_counts, cfg, params)
    # plot_convergence(results_energy, :energy, "convergence_energy.png")
    # plot_enzyme_vs_fd(results_energy, :energy, "enzyme_vs_fd_energy.png")
    # print_final_statistics(results_energy, :energy)

    # ══════════════════════════════════════════════════════════════════════════
    # PART H: MULTI-PARAMETER STUDY (uncomment to enable)
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART H: MULTI-PARAMETER SCALING")
    # println("="^80)
    #
    # p_counts, t_enz, t_fd = run_multiparameter_benchmark(cfg, params, 3)
    # plot_multiparam_scaling(p_counts, t_enz, t_fd, "multiparam_scaling.png")

    # ══════════════════════════════════════════════════════════════════════════
    # SUMMARY
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("SCALING STUDY COMPLETE!")
    # println("="^80)

    return nothing
end

main()