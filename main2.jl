using AccPhyHaissinski 
using Printf

function main()
    ensure_plot_dir()
    params = setup_params()

    println("\n" * "="^80)
    println("ACCELERATOR PHYSICS SIMULATION WITH AUTOMATIC DIFFERENTIATION")
    println("="^80)

    println("\nPhysics Parameters:")
    @printf("  E0 = %.2f GeV, Voltage = %.2f MV\n", params.E0/1e9, params.voltage/1e6)
    @printf("  σ_E0 = %.2f MeV, σ_z0 = %.3f mm\n", params.σ_E0/1e6, params.σ_z0*1e3)

    # ── Simulation settings ───────────────────────────────────────────────────
    n_particles = 100000
    n_turns     = 5000
    nbins       = 256
    use_wakefield = true
    sample_counts = [10, 25, 50, 100, 200]

    println("\nSimulation Settings:")
    println("  n_particles = $n_particles")
    println("  n_turns = $n_turns")
    println("  nbins = $nbins")
    println("  use_wakefield = $use_wakefield")
    println("  sample_counts for convergence = $sample_counts")

    cfg = SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
        n_turns, use_wakefield, true, true, true, true, params.σ_E0, n_particles, nbins,
        params.Rs, params.Qr, params.freq_res
    )

    # ══════════════════════════════════════════════════════════════════════════
    # PART A: HAISSINSKI VALIDATION PLOTS
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART A: HAISSINSKI VALIDATION")
    # println("="^80)

    # histories, final_zs, labels, nbins_val = run_haissinski_validation(params, n_particles, 10000, nbins)

    # plot_bunch_lengthening(final_zs, labels, params, "bunch_lengthening.png")
    # plot_parameter_evolution(histories, labels, "parameter_evolution.png"; exclude_3x_sigma_E=true)
    # plot_wake_diagnostics(histories, nbins_val, "wake_diagnostics.png")

    # # ══════════════════════════════════════════════════════════════════════════
    # # PART B: SANITY CHECK - Phase Space Evolution
    # # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART B: SANITY CHECK - Phase Space Evolution")
    # println("="^80)
    # plot_sanity_check(cfg, params, "sanity_check.png")

    # ══════════════════════════════════════════════════════════════════════════
    # PART C: DISTRIBUTION PARAMETER DERIVATIVES - DETAILED TEST
    # ══════════════════════════════════════════════════════════════════════════
    # println("\n" * "="^80)
    # println("PART C: DISTRIBUTION PARAMETER DERIVATIVES - DETAILED TEST")
    # println("="^80)

    # # Test a few key combinations in detail
    # println("\n--- Testing STD vs VOLTAGE ---")
    # test_results_std_v = test_single_distribution_derivative(
    #     :std, :voltage, cfg, params; n_ad_runs=10, n_fd_runs=100
    # )
    # plot_single_derivative_histograms(test_results_std_v, :std, :voltage,
    #                                  "hist_std_voltage.png")

    # println("\n--- Testing MEAN vs ENERGY ---")
    # test_results_mean_e = test_single_distribution_derivative(
    #     :mean, :energy, cfg, params; n_ad_runs=10, n_fd_runs=100
    # )
    # plot_single_derivative_histograms(test_results_mean_e, :mean, :energy,
    #                                  "hist_mean_energy.png")

    # println("\n--- Testing SKEWNESS vs VOLTAGE ---")
    # test_results_skew_v = test_single_distribution_derivative(
    #     :skewness, :voltage, cfg, params; n_ad_runs=10, n_fd_runs=100
    # )
    # plot_single_derivative_histograms(test_results_skew_v, :skewness, :voltage,
    #                                  "hist_skewness_voltage.png")

    # println("\n--- Testing KURTOSIS vs ENERGY ---")
    # test_results_kurt_e = test_single_distribution_derivative(
    #     :kurtosis, :energy, cfg, params; n_ad_runs=10, n_fd_runs=100
    # )
    # plot_single_derivative_histograms(test_results_kurt_e, :kurtosis, :energy,
    #                                  "hist_kurtosis_energy.png")

    # ══════════════════════════════════════════════════════════════════════════
    # PART D: FULL CONVERGENCE STUDY - ALL DISTRIBUTION PARAMETERS
    # ══════════════════════════════════════════════════════════════════════════
    println("\n" * "="^80)
    println("PART D: FULL CONVERGENCE STUDY - ALL DISTRIBUTION PARAMETERS")
    println("="^80)

    # Run convergence study for all combinations
    all_results = run_all_distribution_derivatives_convergence(sample_counts, cfg, params)

    # Generate plots
    plot_distribution_derivative_convergence(all_results, "distribution_derivatives_convergence.png")
    plot_distribution_derivative_errors(all_results, "distribution_derivatives_errors.png")
    plot_all_derivatives_comparison(all_results, "all_derivatives_comparison.png")

    # Print summary
    print_convergence_summary(all_results)

    # Export data
    export_convergence_data(all_results, "convergence_data.txt")

    # ══════════════════════════════════════════════════════════════════════════
    # PART E: INDIVIDUAL DISTRIBUTION PARAMETER CONVERGENCE
    # ══════════════════════════════════════════════════════════════════════════
    println("\n" * "="^80)
    println("PART E: INDIVIDUAL DISTRIBUTION PARAMETER CONVERGENCE DETAILS")
    println("="^80)

    # Test each distribution parameter individually with more samples
    detailed_sample_counts = [5, 10, 25, 50, 100, 250]

    println("\n--- STD vs VOLTAGE (detailed) ---")
    results_std_v = run_distribution_derivative_convergence(
        :std, :voltage, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- STD vs ENERGY (detailed) ---")
    results_std_e = run_distribution_derivative_convergence(
        :std, :energy, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- MEAN vs VOLTAGE (detailed) ---")
    results_mean_v = run_distribution_derivative_convergence(
        :mean, :voltage, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- MEAN vs ENERGY (detailed) ---")
    results_mean_e = run_distribution_derivative_convergence(
        :mean, :energy, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- SKEWNESS vs VOLTAGE (detailed) ---")
    results_skew_v = run_distribution_derivative_convergence(
        :skewness, :voltage, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- SKEWNESS vs ENERGY (detailed) ---")
    results_skew_e = run_distribution_derivative_convergence(
        :skewness, :energy, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- KURTOSIS vs VOLTAGE (detailed) ---")
    results_kurt_v = run_distribution_derivative_convergence(
        :kurtosis, :voltage, detailed_sample_counts, cfg, params, 42
    )

    println("\n--- KURTOSIS vs ENERGY (detailed) ---")
    results_kurt_e = run_distribution_derivative_convergence(
        :kurtosis, :energy, detailed_sample_counts, cfg, params, 42
    )

    # Create detailed results dict
    detailed_results = Dict(
        (:std, :voltage) => results_std_v,
        (:std, :energy) => results_std_e,
        (:mean, :voltage) => results_mean_v,
        (:mean, :energy) => results_mean_e,
        (:skewness, :voltage) => results_skew_v,
        (:skewness, :energy) => results_skew_e,
        (:kurtosis, :voltage) => results_kurt_v,
        (:kurtosis, :energy) => results_kurt_e
    )

    # Generate detailed plots
    plot_distribution_derivative_convergence(detailed_results, "detailed_convergence.png")
    plot_distribution_derivative_errors(detailed_results, "detailed_errors.png")
    plot_all_derivatives_comparison(detailed_results, "detailed_comparison.png")

    # Export detailed data
    export_convergence_data(detailed_results, "detailed_convergence_data.txt")



    # ══════════════════════════════════════════════════════════════════════════
    # OPTIONAL PARTS (commented out for faster testing, uncomment to enable)
    # ══════════════════════════════════════════════════════════════════════════

    # println("\n" * "="^80)
    # println("PART G: STEP SIZE TUNING STUDY")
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

    # println("\n" * "="^80)
    # println("PART H: TIMING STUDY")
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

    # println("\n" * "="^80)
    # println("PART I: SCALING STUDY - ENZYME ONLY")
    # println("="^80)
    #
    # cfg_scaling = SimulationConfig(
    #     params.E0, params.mass, params.voltage, params.harmonic,
    #     params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
    #     n_turns, use_wakefield, true, true, true, true, params.σ_E0, n_particles, nbins,
    #     params.Rs, params.Qr, params.freq_res
    # )
    #
    # particle_counts = [10000, 50000, 75000, 100000]
    # turn_counts = [500, 1000, 2000, 5000]
    #
    # println("\n--- VOLTAGE ---")
    # scaling_particles_v = run_scaling_study_particles(:voltage, particle_counts, cfg_scaling, params)
    # scaling_turns_v = run_scaling_study_turns(:voltage, turn_counts, cfg_scaling, params)
    # plot_scaling_study(scaling_particles_v, scaling_turns_v, :voltage, "scaling_study_voltage.png")
    # plot_scaling_resources(scaling_particles_v, scaling_turns_v, :voltage, "resource_scaling_voltage.png")
    #
    # println("\n--- ENERGY ---")
    # scaling_particles_e = run_scaling_study_particles(:energy, particle_counts, cfg_scaling, params)
    # scaling_turns_e = run_scaling_study_turns(:energy, turn_counts, cfg_scaling, params)
    # plot_scaling_study(scaling_particles_e, scaling_turns_e, :energy, "scaling_study_energy.png")
    # plot_scaling_resources(scaling_particles_e, scaling_turns_e, :energy, "resource_scaling_energy.png")

    # println("\n" * "="^80)
    # println("PART J: CONVERGENCE STUDY - ORIGINAL")
    # println("="^80)
    #
    # results_voltage = run_convergence_study(:voltage, sample_counts, cfg, params)
    # plot_convergence(results_voltage, :voltage, "convergence_voltage.png")
    # plot_enzyme_vs_fd(results_voltage, :voltage, "enzyme_vs_fd_voltage.png")
    # print_final_statistics(results_voltage, :voltage)
    #
    # results_energy = run_convergence_study(:energy, sample_counts, cfg, params)
    # plot_convergence(results_energy, :energy, "convergence_energy.png")
    # plot_enzyme_vs_fd(results_energy, :energy, "enzyme_vs_fd_energy.png")
    # print_final_statistics(results_energy, :energy)

    # println("\n" * "="^80)
    # println("PART K: MULTI-PARAMETER STUDY")
    # println("="^80)
    #
    # p_counts, t_enz, t_fd = run_multiparameter_benchmark(cfg, params, 3)
    # plot_multiparam_scaling(p_counts, t_enz, t_fd, "multiparam_scaling.png")

    # ══════════════════════════════════════════════════════════════════════════
    # SUMMARY
    # ══════════════════════════════════════════════════════════════════════════
    println("\n" * "="^80)
    println("SIMULATION COMPLETE!")
    println("="^80)


    return nothing
end

main()