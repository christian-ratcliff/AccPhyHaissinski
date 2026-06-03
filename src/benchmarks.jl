"""
    Benchmark and study functions: scaling, timing, convergence, step size tuning,
    multi-parameter gradient benchmarks, sanity checks, and Haissinski validation.
"""

# =============================================================================
# SANITY CHECK
# =============================================================================

function run_with_diagnostics(cfg::SimulationConfig, params, seed::Int)
    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
    )

    z_start = copy(z_init)
    ΔE_start = copy(ΔE_init)

    z = copy(z_init)
    ΔE = copy(ΔE_init)

    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    buffers.random_buffer .= random_vals
    history = create_history(cfg.n_turns, cfg.nbins)

    evolve_instrumented!(z, ΔE, cfg, buffers, history)

    return (
        z_start = z_start, ΔE_start = ΔE_start,
        z_end = z, ΔE_end = ΔE,
        σ_z_start = std(z_start), σ_E_start = std(ΔE_start),
        σ_z_end = std(z), σ_E_end = std(ΔE),
        σ_z0 = params.σ_z0, σ_E0 = params.σ_E0,
        history = history
    )
end

# =============================================================================
# STEP SIZE TUNING STUDY
# =============================================================================

function run_step_size_study(param_type::Symbol, cfg::SimulationConfig, params, seed::Int)
    println("\n  Running step size study for $param_type...")

    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
    )

    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

    param_value = param_type == :voltage ? cfg.voltage_base : cfg.E0_base

    _, enzyme_deriv = compute_enzyme_derivative(param_type, param_value, cfg,
                                                z_init, ΔE_init, random_vals, buffers)

    rel_epsilons = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10]
    fd_derivs = Float64[]
    errors = Float64[]

    for rel_ε in rel_epsilons
        fd_deriv = finite_diff_derivative(param_type, param_value, cfg, z_init, ΔE_init, random_vals, buffers; rel_ε=rel_ε)
        push!(fd_derivs, fd_deriv)
        push!(errors, abs(fd_deriv - enzyme_deriv))
    end

    return (
        rel_epsilons = rel_epsilons,
        fd_derivs = fd_derivs,
        enzyme_deriv = enzyme_deriv,
        errors = errors,
        param_value = param_value
    )
end

# =============================================================================
# TIMING STUDY
# =============================================================================

function run_timing_study(param_type::Symbol, cfg::SimulationConfig, params)
    println("\n  Running timing study for $param_type using BenchmarkTools...")

    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 42
    )
    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    param_value = param_type == :voltage ? cfg.voltage_base : cfg.E0_base

    println("    Benchmarking Enzyme AD...")
    b_enz = @benchmark compute_enzyme_derivative($param_type, $param_value, $cfg,
                                                 $z_init, $ΔE_init, $random_vals, $buffers)

    println("    Benchmarking Finite Difference...")
    b_fd = @benchmark finite_diff_derivative($param_type, $param_value, $cfg,
                                             $z_init, $ΔE_init, $random_vals, $buffers)

    println("    Benchmarking Forward Pass...")
    run_fn = param_type == :voltage ? run_enzyme_forward_voltage : run_enzyme_forward_energy
    b_fwd = @benchmark $run_fn($param_value, $cfg, $z_init, $ΔE_init, $random_vals, $buffers)

    return (
        enzyme_times = b_enz.times ./ 1e9,
        fd_times = b_fd.times ./ 1e9,
        forward_times = b_fwd.times ./ 1e9,
        enzyme_mean = mean(b_enz).time / 1e9,
        enzyme_std = std(b_enz).time / 1e9,
        fd_mean = mean(b_fd).time / 1e9,
        fd_std = std(b_fd).time / 1e9,
        forward_mean = mean(b_fwd).time / 1e9,
        forward_std = std(b_fwd).time / 1e9
    )
end

# =============================================================================
# SCALING STUDY (Enzyme only)
# =============================================================================

function run_scaling_study_particles(param_type::Symbol, particle_counts::Vector{Int},
                                    base_cfg::SimulationConfig, params)
    println("\n  Running particle scaling study for $param_type (Enzyme only)...")

    results = Dict{Int, NamedTuple}()

    for n_particles in particle_counts
        print("    n_particles=$n_particles: ")

        cfg = SimulationConfig(
            base_cfg.E0_base, base_cfg.mass, base_cfg.voltage_base, base_cfg.harmonic,
            base_cfg.radius_base, base_cfg.pipe_radius, base_cfg.α_c_base, base_cfg.ϕs_base,
            base_cfg.freq_rf_base, base_cfg.n_turns, base_cfg.use_wakefield, base_cfg.update_η,
            base_cfg.update_E0, base_cfg.SR_damping, base_cfg.use_excitation, base_cfg.σ_E0,
            n_particles, base_cfg.nbins, base_cfg.Rs, base_cfg.Qr, base_cfg.freq_res
        )

        z_init, ΔE_init, random_vals = generate_initial_conditions(
            n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 42
        )
        buffers = create_enzyme_buffers(n_particles, cfg.n_turns, cfg.nbins)
        param_value = param_type == :voltage ? cfg.voltage_base : cfg.E0_base

        b_enz = @benchmark compute_enzyme_derivative($param_type, $param_value, $cfg,
                                                     $z_init, $ΔE_init, $random_vals, $buffers) samples=5 seconds=10

        m_enz = median(b_enz)

        results[n_particles] = (
            enzyme_time = m_enz.time / 1e9,
            enzyme_mem  = m_enz.memory,
            enzyme_allocs = m_enz.allocs
        )

        @printf("enzyme=%.3fs (%.1f MB, %d allocs)\n",
                results[n_particles].enzyme_time,
                results[n_particles].enzyme_mem / 1024^2,
                results[n_particles].enzyme_allocs)
    end
    return results
end

function run_scaling_study_turns(param_type::Symbol, turn_counts::Vector{Int},
                                base_cfg::SimulationConfig, params)
    println("\n  Running turn scaling study for $param_type (Enzyme only)...")

    results = Dict{Int, NamedTuple}()

    for n_turns in turn_counts
        print("    n_turns=$n_turns: ")

        cfg = SimulationConfig(
            base_cfg.E0_base, base_cfg.mass, base_cfg.voltage_base, base_cfg.harmonic,
            base_cfg.radius_base, base_cfg.pipe_radius, base_cfg.α_c_base, base_cfg.ϕs_base,
            base_cfg.freq_rf_base, n_turns, base_cfg.use_wakefield, base_cfg.update_η,
            base_cfg.update_E0, base_cfg.SR_damping, base_cfg.use_excitation, base_cfg.σ_E0,
            base_cfg.n_particles, base_cfg.nbins, base_cfg.Rs, base_cfg.Qr, base_cfg.freq_res
        )

        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, n_turns, params.σ_z0, params.σ_E0, 42
        )
        buffers = create_enzyme_buffers(cfg.n_particles, n_turns, cfg.nbins)
        param_value = param_type == :voltage ? cfg.voltage_base : cfg.E0_base

        b_enz = @benchmark compute_enzyme_derivative($param_type, $param_value, $cfg,
                                                     $z_init, $ΔE_init, $random_vals, $buffers) samples=5 seconds=10

        m_enz = median(b_enz)

        results[n_turns] = (
            enzyme_time = m_enz.time / 1e9,
            enzyme_mem  = m_enz.memory,
            enzyme_allocs = m_enz.allocs
        )

        @printf("enzyme=%.3fs (%.1f MB, %d allocs)\n",
                results[n_turns].enzyme_time,
                results[n_turns].enzyme_mem / 1024^2,
                results[n_turns].enzyme_allocs)
    end
    return results
end

# =============================================================================
# CONVERGENCE STUDY (legacy — per-seed primals + derivatives)
# =============================================================================

function run_single_sample(param_type::Symbol, cfg::SimulationConfig, params, seed::Int, buffers::EnzymeBuffers)
    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
    )

    param_value = param_type == :voltage ? cfg.voltage_base : cfg.E0_base

    primal, enzyme_deriv = compute_enzyme_derivative(param_type, param_value, cfg,
                                                     z_init, ΔE_init, random_vals, buffers)
    fd_deriv = finite_diff_derivative(param_type, param_value, cfg,
                                      z_init, ΔE_init, random_vals, buffers)

    return (primal=primal, enzyme_deriv=enzyme_deriv, fd_deriv=fd_deriv)
end

function run_convergence_study(param_type::Symbol, sample_counts::Vector{Int},
                               cfg::SimulationConfig, params)
    results = Dict{Int, NamedTuple}()

    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

    for n_samples in sample_counts
        primals = Float64[]
        enzyme_derivs = Float64[]
        fd_derivs = Float64[]

        print("  n=$n_samples: ")
        for i in 1:n_samples
            result = run_single_sample(param_type, cfg, params, 1000 + i, buffers)
            push!(primals, result.primal)
            push!(enzyme_derivs, result.enzyme_deriv)
            push!(fd_derivs, result.fd_deriv)
        end

        results[n_samples] = (
            primals = primals,
            enzyme_derivs = enzyme_derivs,
            fd_derivs = fd_derivs,
            primal_mean = mean(primals),
            primal_median = median(primals),
            primal_std = std(primals),
            primal_sem = std(primals)/sqrt(n_samples),
            enzyme_mean = mean(enzyme_derivs),
            enzyme_median = median(enzyme_derivs),
            enzyme_std = std(enzyme_derivs),
            enzyme_sem = std(enzyme_derivs)/sqrt(n_samples),
            fd_mean = mean(fd_derivs),
            fd_median = median(fd_derivs),
            fd_std = std(fd_derivs),
            fd_sem = std(fd_derivs)/sqrt(n_samples)
        )

        @printf("primal=%.4f±%.4f, enzyme=%.2e±%.2e\n",
                results[n_samples].primal_mean, results[n_samples].primal_sem,
                results[n_samples].enzyme_mean, results[n_samples].enzyme_sem)
    end

    return results
end

# =============================================================================
# AD vs FD CONVERGENCE STUDY (paired, for convergence + correlation plots)
# =============================================================================

"""
    running_stats(vals)

Compute running mean and SEM for a vector of values.
Returns (running_mean, running_sem) vectors of the same length.
"""
function running_stats(vals::Vector{Float64})
    n = length(vals)
    rmean = similar(vals)
    rsem  = similar(vals)
    for k in 1:n
        rmean[k] = mean(@view vals[1:k])
        rsem[k]  = k >= 2 ? std(@view vals[1:k]) / sqrt(k) : NaN
    end
    return rmean, rsem
end

"""
    collect_paired_samples(dist_param, n_samples, cfg, params; param_type=:voltage)

Collect paired AD and FD derivatives on identical initial conditions per seed.
Each sample uses a different random seed but AD and FD see the same realization.

Returns (ad_vals, fd_vals) — vectors of length n_samples.
"""
function collect_paired_samples(dist_param::Symbol, n_samples::Int,
                                cfg::SimulationConfig, params;
                                param_type::Symbol=:voltage)

    # Select forward function based on dist_param and param_type
    forward_fn = nothing
    if dist_param == :std
        forward_fn = param_type == :voltage ? run_enzyme_forward_voltage : run_enzyme_forward_energy
    elseif dist_param == :mean
        forward_fn = param_type == :voltage ? run_enzyme_forward_mean_voltage : run_enzyme_forward_mean_energy
    elseif dist_param == :skewness
        forward_fn = param_type == :voltage ? run_enzyme_forward_skewness_voltage : run_enzyme_forward_skewness_energy
    elseif dist_param == :kurtosis
        forward_fn = param_type == :voltage ? run_enzyme_forward_kurtosis_voltage : run_enzyme_forward_kurtosis_energy
    else
        error("Unknown dist_param: $dist_param")
    end

    param_value = param_type == :voltage ? params.voltage : params.E0

    println("\n" * "="^70)
    println("  $(uppercase(string(dist_param)))(ΔE) w.r.t. $(uppercase(string(param_type)))  —  $n_samples samples")
    println("="^70)

    ad_vals = Float64[]
    fd_vals = Float64[]

    # Pre-allocate reusable buffers (primal + shadow)
    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    shadow  = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)

    for i in 1:n_samples
        seed = 1000 + i * 137

        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
        )

        # AD (shadow zeroed inside ad_derivative)
        ad_val, _ = ad_derivative(forward_fn, param_value, cfg,
                                  z_init, ΔE_init, random_vals, buffers, shadow)

        # FD (same realization)
        fd_val = fd_derivative(forward_fn, param_value, cfg,
                               z_init, ΔE_init, random_vals)

        push!(ad_vals, ad_val)
        push!(fd_vals, fd_val)

        err     = abs(ad_val - fd_val)
        rel_err = abs(ad_val) > 0 ? err / abs(ad_val) * 100 : NaN
        if i <= 5 || i % 10 == 0 || i == n_samples
            @printf("  %3d/%d  AD=%+.6e  FD=%+.6e  |err|=%.2e (%.1f%%)\n",
                    i, n_samples, ad_val, fd_val, err, rel_err)
        end
    end

    corr = length(ad_vals) > 2 ? cor(ad_vals, fd_vals) : NaN
    println("\n  Summary:")
    @printf("    AD  mean: %+.6e ± %.6e\n", mean(ad_vals), std(ad_vals))
    @printf("    FD  mean: %+.6e ± %.6e\n", mean(fd_vals), std(fd_vals))
    @printf("    Correlation (per-seed): %.6f\n", corr)
    @printf("    Mean |AD−FD|: %.6e\n", mean(abs.(ad_vals .- fd_vals)))

    return ad_vals, fd_vals
end

# =============================================================================
# MULTI-PARAMETER SCALING BENCHMARK
# =============================================================================

function run_multiparameter_benchmark(cfg::SimulationConfig, params, n_trials=5)
    println("\n  Running Multi-Parameter Scaling Benchmark...")
    println("    (Comparing Time vs Number of Parameters for Gradient)")

    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    z_init, ΔE_init, random_vals = generate_initial_conditions(
        cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 1234
    )
    buffers.random_buffer .= random_vals

    base_params = [cfg.voltage_base, cfg.E0_base, cfg.ϕs_base, cfg.α_c_base, cfg.radius_base]

    param_counts = 1:5
    enzyme_times = Float64[]
    fd_times = Float64[]

    # Warmup
    _p = [base_params[1]]
    _dp = zero(_p)
    Enzyme.autodiff(Enzyme.Reverse, run_enzyme_multiparam_wrapper,
                    Enzyme.Duplicated(_p, _dp),
                    Enzyme.Const(z_init), Enzyme.Const(ΔE_init), Enzyme.Const(cfg), Enzyme.Const(buffers))

    for k in param_counts
        p_vec = base_params[1:k]
        dp_vec = zero(p_vec)

        ts_enz = Float64[]
        for _ in 1:n_trials
            fill!(dp_vec, 0.0)
            t = @elapsed Enzyme.autodiff(Enzyme.Reverse, run_enzyme_multiparam_wrapper,
                                         Enzyme.Duplicated(p_vec, dp_vec),
                                         Enzyme.Const(z_init), Enzyme.Const(ΔE_init), Enzyme.Const(cfg), Enzyme.Const(buffers))
            push!(ts_enz, t)
        end
        push!(enzyme_times, minimum(ts_enz))

        ts_fd = Float64[]
        for _ in 1:n_trials
            t = @elapsed begin
                f0 = run_enzyme_multiparam_wrapper(p_vec, z_init, ΔE_init, cfg, buffers)
                for i in 1:k
                    p_temp = copy(p_vec)
                    p_temp[i] *= 1.0001
                    _ = run_enzyme_multiparam_wrapper(p_temp, z_init, ΔE_init, cfg, buffers)
                end
            end
            push!(ts_fd, t)
        end
        push!(fd_times, minimum(ts_fd))

        @printf("    k=%d Params: Enzyme=%.3fs, FD=%.3fs (Speedup=%.2fx)\n",
                k, enzyme_times[end], fd_times[end], fd_times[end]/enzyme_times[end])
    end

    return param_counts, enzyme_times, fd_times
end

# =============================================================================
# HAISSINSKI VALIDATION
# =============================================================================

function run_haissinski_validation(params, n_particles::Int, n_turns::Int, nbins::Int)
    println("\n=== STARTING HAISSINSKI VALIDATION ===")

    z_init = randn(n_particles) .* params.σ_z0
    ΔE_init = randn(n_particles) .* params.σ_E0
    rand_buf = randn(n_particles * n_turns)

    cases = [("No Wake", 0.0), ("Wake 1x", 1.0), ("Wake 3x", 3.0)]
    histories = []
    final_zs = []
    labels = String[]

    for (label, mult) in cases
        cfg = SimulationConfig(params.E0, params.mass, params.voltage, params.harmonic,
            params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
            n_turns, (mult > 0.0), true, true, true, true, params.σ_E0, n_particles, nbins,
            params.Rs * mult, params.Qr, params.freq_res)

        z, ΔE = copy(z_init), copy(ΔE_init)
        buf = create_enzyme_buffers(n_particles, n_turns, nbins)
        buf.random_buffer .= rand_buf
        hist = create_history(n_turns, nbins)

        evolve_instrumented!(z, ΔE, cfg, buf, hist)
        push!(histories, hist)
        push!(final_zs, z)
        push!(labels, label)
        println("  $label: final σ_z = $(round(std(z)*1000, digits=3)) mm")
    end

    return histories, final_zs, labels, nbins
end

# =============================================================================
# PRINT STATISTICS
# =============================================================================

function print_final_statistics(results::Dict{Int, NamedTuple}, param_type::Symbol)
    max_n = maximum(keys(results))
    r = results[max_n]

    println("\n" * "="^70)
    println("FINAL STATISTICS: $param_type (n=$max_n samples)")
    println("="^70)

    println("\nPRIMAL (σ_E in MeV):")
    println("  Mean:   $(@sprintf("%.6f", r.primal_mean))")
    println("  Median: $(@sprintf("%.6f", r.primal_median))")
    println("  Std:    $(@sprintf("%.6f", r.primal_std))")
    println("  SEM:    $(@sprintf("%.6f", r.primal_sem))")

    println("\nENZYME DERIVATIVE:")
    println("  Mean:   $(@sprintf("%+.6e", r.enzyme_mean))")
    println("  Median: $(@sprintf("%+.6e", r.enzyme_median))")
    println("  Std:    $(@sprintf("%.6e", r.enzyme_std))")
    println("  SEM:    $(@sprintf("%.6e", r.enzyme_sem))")

    println("\nFINITE DIFFERENCE DERIVATIVE:")
    println("  Mean:   $(@sprintf("%+.6e", r.fd_mean))")
    println("  Median: $(@sprintf("%+.6e", r.fd_median))")
    println("  Std:    $(@sprintf("%.6e", r.fd_std))")
    println("  SEM:    $(@sprintf("%.6e", r.fd_sem))")

    println("\nAGREEMENT:")
    correlation = cor(r.enzyme_derivs, r.fd_derivs)
    println("  Correlation: $(@sprintf("%.6f", correlation))")
    println("  Mean diff:   $(@sprintf("%.2e", r.enzyme_mean - r.fd_mean))")
end