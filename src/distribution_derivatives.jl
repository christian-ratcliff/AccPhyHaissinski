"""
    Distribution parameter derivative convergence study.
    Tests that finite differences converges to automatic differentiation.
"""

using Statistics
using Printf

# =============================================================================
# CONVERGENCE STUDY FOR DISTRIBUTION PARAMETER DERIVATIVES
# =============================================================================

struct DistributionDerivativeResults
    n_samples::Vector{Int}
    ad_derivatives::Vector{Float64}
    fd_derivatives::Vector{Vector{Float64}}  # Multiple FD runs per sample count
    fd_means::Vector{Float64}
    fd_stds::Vector{Float64}
    param_values::Vector{Float64}
    dist_param::Symbol
    input_param::Symbol
end

function run_distribution_derivative_convergence(dist_param::Symbol, input_param::Symbol,
                                                 sample_counts::Vector{Int}, cfg::SimulationConfig,
                                                 params, seed::Int=42)
    
    n_samples_per_count = length(sample_counts)
    ad_derivatives = zeros(n_samples_per_count)
    fd_derivatives = [Float64[] for _ in 1:n_samples_per_count]
    fd_means = zeros(n_samples_per_count)
    fd_stds = zeros(n_samples_per_count)
    param_values = zeros(n_samples_per_count)
    
    param_value = input_param == :voltage ? params.voltage : params.E0
    
    println("\n" * "="^80)
    println("DISTRIBUTION DERIVATIVE CONVERGENCE STUDY")
    println("  Distribution parameter: $dist_param")
    println("  Input parameter: $input_param")
    println("  Base parameter value: $(param_value)")
    println("="^80)
    
    for (idx, n_samples) in enumerate(sample_counts)
        println("\nSample count: $n_samples")
        
        # Generate initial conditions with fixed seed for AD
        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
        )
        
        buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
        
        # Compute AD derivative (deterministic)
        println("  Computing AD derivative...")
        ad_deriv, ad_value = compute_distribution_derivative(
            dist_param, input_param, param_value, cfg,
            z_init, ΔE_init, random_vals, buffers
        ) 
        

        ad_derivatives[idx] = ad_deriv
        param_values[idx] = ad_value
        
        println("    AD derivative: $ad_deriv")
        println("    Output value: $ad_value")
        
        # Compute FD derivatives with multiple random seeds
        println("  Computing $n_samples FD derivatives...")
        fd_vals = Float64[]
        for sample_idx in 1:n_samples
            z_init_fd, ΔE_init_fd, random_vals_fd = generate_initial_conditions(
                cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0,
                seed + 1000 * idx + sample_idx
            )
            
            buffers_fd = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
            
            fd_deriv = finite_diff_distribution_derivative(
                dist_param, input_param, param_value, cfg,
                z_init_fd, ΔE_init_fd, random_vals_fd, buffers_fd
            )
            
            push!(fd_vals, fd_deriv)
        end
        
        fd_derivatives[idx] = fd_vals
        fd_means[idx] = mean(fd_vals)
        fd_stds[idx] = std(fd_vals)
        
        println("    FD mean: $(fd_means[idx]) ± $(fd_stds[idx])")
        println("    |AD - FD_mean|: $(abs(ad_deriv - fd_means[idx]))")
        println("    Relative error: $(abs(ad_deriv - fd_means[idx]) / abs(ad_deriv) * 100)%")
    end
    
    return DistributionDerivativeResults(
        sample_counts, ad_derivatives, fd_derivatives,
        fd_means, fd_stds, param_values, dist_param, input_param
    )
end

function run_all_distribution_derivatives_convergence(sample_counts::Vector{Int},
                                                       cfg::SimulationConfig,
                                                       params)
    results = Dict()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    for dist_param in dist_params
        for input_param in input_params
            key = (dist_param, input_param)
            results[key] = run_distribution_derivative_convergence(
                dist_param, input_param, sample_counts, cfg, params, 42
            )
        end
    end
    
    return results
end

# =============================================================================
# REPORTING
# =============================================================================

function print_convergence_summary(results::Dict)
    println("\n" * "="^80)
    println("CONVERGENCE SUMMARY - ALL DISTRIBUTION PARAMETERS")
    println("="^80)
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    for dist_param in dist_params
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]
            
            println("\n$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))")
            println("-"^80)
            
            # Find best convergence (highest sample count)
            best_idx = length(res.n_samples)
            ad_val = res.ad_derivatives[best_idx]
            fd_mean = res.fd_means[best_idx]
            fd_std = res.fd_stds[best_idx]
            
            @printf("  AD derivative:       %.6e\n", ad_val)
            @printf("  FD mean (n=%d):     %.6e ± %.6e\n", 
                    res.n_samples[best_idx], fd_mean, fd_std)
            @printf("  Absolute error:      %.6e\n", abs(ad_val - fd_mean))
            @printf("  Relative error:      %.4f%%\n", 
                    abs(ad_val - fd_mean) / abs(ad_val) * 100)
            
            # Check if FD converged to within 3 sigma of AD
            if abs(ad_val - fd_mean) <= 3 * fd_std
                println("  ✓ Converged within 3σ")
            else
                println("  ✗ Not converged within 3σ")
            end
        end
    end
end

function export_convergence_data(results::Dict, filename::String="convergence_data.txt")
    filepath = joinpath(PLOT_DIR, filename)
    
    open(filepath, "w") do io
        println(io, "Distribution Parameter Derivative Convergence Data")
        println(io, "="^80)
        
        dist_params = [:std, :mean, :skewness, :kurtosis]
        input_params = [:voltage, :energy]
        
        for dist_param in dist_params
            for input_param in input_params
                key = (dist_param, input_param)
                res = results[key]
                
                println(io, "\n$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))")
                println(io, "-"^80)
                println(io, "n_samples\tAD_deriv\tFD_mean\tFD_std\tabs_error\trel_error_%")
                
                for i in 1:length(res.n_samples)
                    abs_err = abs(res.ad_derivatives[i] - res.fd_means[i])
                    rel_err = abs_err / abs(res.ad_derivatives[i]) * 100
                    
                    @printf(io, "%d\t%.6e\t%.6e\t%.6e\t%.6e\t%.4f\n",
                            res.n_samples[i], res.ad_derivatives[i],
                            res.fd_means[i], res.fd_stds[i],
                            abs_err, rel_err)
                end
            end
        end
    end
    
    println("\nConvergence data exported to: $filepath")
end

# =============================================================================
# SINGLE PARAMETER DETAILED TEST
# =============================================================================

function test_single_distribution_derivative(dist_param::Symbol, input_param::Symbol,
                                             cfg::SimulationConfig, params;
                                             n_ad_runs::Int=10, n_fd_runs::Int=100)
    
    param_value = input_param == :voltage ? params.voltage : params.E0
    
    println("\n" * "="^80)
    println("DETAILED SINGLE PARAMETER TEST")
    println("  Distribution parameter: $dist_param")
    println("  Input parameter: $input_param")
    println("  Parameter value: $param_value")
    println("  AD runs: $n_ad_runs")
    println("  FD runs: $n_fd_runs")
    println("="^80)
    
    # Run AD multiple times with different seeds
    ad_values = Float64[]
    ad_output_values = Float64[]
    
    println("\nRunning AD with different random seeds...")
    for run in 1:n_ad_runs
        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 42 + run * 100
        )
        
        buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
        
        ad_deriv, ad_output = compute_distribution_derivative(
            dist_param, input_param, param_value, cfg,
            z_init, ΔE_init, random_vals, buffers
        )
        
        push!(ad_values, ad_deriv)
        push!(ad_output_values, ad_output)
        
        if run <= 5
            @printf("  Run %2d: deriv = %.6e, output = %.6e\n", run, ad_deriv, ad_output)
        end
    end
    
    ad_mean = mean(ad_values)
    ad_std = std(ad_values)
    
    println("\nAD Statistics:")
    @printf("  Mean:   %.6e\n", ad_mean)
    @printf("  Std:    %.6e\n", ad_std)
    @printf("  CV:     %.4f%%\n", ad_std / abs(ad_mean) * 100)
    
    # Run FD multiple times
    fd_values = Float64[]
    
    println("\nRunning FD with different random seeds...")
    for run in 1:n_fd_runs
        println("  [DEBUG] Starting FD run $run/$n_fd_runs...")
        
        println("    [DEBUG] Generating initial conditions...")
        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, 42 + run * 200
        )
        
        println("    [DEBUG] Creating buffers...")
        buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
        
        println("    [DEBUG] Calling finite_diff_distribution_derivative...")
        fd_deriv = finite_diff_distribution_derivative(
            dist_param, input_param, param_value, cfg,
            z_init, ΔE_init, random_vals, buffers
        )
        
        println("    [DEBUG] Got result, pushing to array...")
        push!(fd_values, fd_deriv)
        
        if run <= 5
            @printf("  Run %2d: deriv = %.6e\n", run, fd_deriv)
        elseif run % 10 == 0
            @printf("  Run %2d: deriv = %.6e\n", run, fd_deriv)
        end
    end
    
    fd_mean = mean(fd_values)
    fd_std = std(fd_values)
    
    println("\nFD Statistics:")
    @printf("  Mean:   %.6e\n", fd_mean)
    @printf("  Std:    %.6e\n", fd_std)
    @printf("  CV:     %.4f%%\n", fd_std / abs(fd_mean) * 100)
    
    println("\nComparison:")
    @printf("  |AD_mean - FD_mean|: %.6e\n", abs(ad_mean - fd_mean))
    @printf("  Relative difference: %.4f%%\n", abs(ad_mean - fd_mean) / abs(ad_mean) * 100)
    @printf("  Z-score (FD vs AD): %.4f\n", abs(ad_mean - fd_mean) / sqrt(ad_std^2 / n_ad_runs + fd_std^2 / n_fd_runs))
    
    # Statistical test
    combined_se = sqrt(ad_std^2 / n_ad_runs + fd_std^2 / n_fd_runs)
    z_score = abs(ad_mean - fd_mean) / combined_se
    

    
    return (ad_mean=ad_mean, ad_std=ad_std, fd_mean=fd_mean, fd_std=fd_std,
            ad_values=ad_values, fd_values=fd_values)
end