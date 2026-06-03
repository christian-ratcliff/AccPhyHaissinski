using AccPhyHaissinski
using Printf

function main(; n_samples::Int=50)
    ensure_plot_dir()
    params = setup_params()

    println("\n" * "="^70)
    println("  AD vs FD CONVERGENCE STUDY")
    println("="^70)
    println("\n  Comparing Std(ΔE) and Mean(ΔE) w.r.t. Voltage")
    println("  Samples per observable: $n_samples")

    n_particles = 100_000
    n_turns     = 500
    nbins       = 128

    cfg = make_config(params;
        n_turns     = n_turns,
        n_particles = n_particles,
        nbins       = nbins,
        use_wakefield = true
    )

    @printf("\n  Physics:  E0=%.2f GeV, V=%.2f MV, σ_z0=%.3f mm, σ_E0=%.2f MeV\n",
            params.E0/1e9, params.voltage/1e6, params.σ_z0*1e3, params.σ_E0/1e6)
    @printf("  Sim:      %d particles, %d turns, %d bins, wakefield ON\n\n",
            n_particles, n_turns, nbins)

    # ── Collect paired samples ───────────────────────────────────────────────
    ad_std,  fd_std  = collect_paired_samples(:std,  n_samples, cfg, params; param_type=:voltage)
    ad_mean, fd_mean = collect_paired_samples(:mean, n_samples, cfg, params; param_type=:voltage)

    # ── Plots ────────────────────────────────────────────────────────────────
    println("\n" * "="^70)
    println("  GENERATING PLOTS")
    println("="^70)

    plot_ad_fd_convergence(ad_std, fd_std, ad_mean, fd_mean,
                           "ad_fd_convergence.png")
    plot_ad_fd_correlation(ad_std, fd_std, ad_mean, fd_mean,
                           "ad_fd_correlation.png")

    println("\n" * "="^70)
    println("  DONE — 2 plots saved to $PLOT_DIR/")
    println("="^70)

    return (ad_std=ad_std, fd_std=fd_std, ad_mean=ad_mean, fd_mean=fd_mean)
end

results = main(n_samples=25)