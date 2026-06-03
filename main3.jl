using AccPhyHaissinski
using Statistics
using Printf
using CairoMakie
using JLD2  

# =============================================================================
# DATA COLLECTION FOR AD DERIVATIVES
# =============================================================================

struct ADDerivativeAnalysis
    dist_param::Symbol
    input_param::Symbol
    derivatives::Vector{Float64}
    output_values::Vector{Float64}
    seeds::Vector{Int}
    param_value::Float64
end

function collect_ad_derivatives(dist_param::Symbol, input_param::Symbol,
                                n_samples::Int, cfg::SimulationConfig, params;
                                base_seed::Int=42, save_dir::String="ad_data")
    
    # Create save directory
    mkpath(save_dir)
    
    param_value = input_param == :voltage ? params.voltage : params.E0
    save_file = joinpath(save_dir, "$(dist_param)_$(input_param).jld2")
    
    derivatives = Float64[]
    output_values = Float64[]
    seeds = Int[]
    
    # Check if we can resume from saved data
    start_idx = 1
    if isfile(save_file)
        println("Collecting $n_samples AD samples for $(dist_param) vs $(input_param)...")
        println("  Found existing data, resuming...")
        data = load(save_file)
        derivatives = data["derivatives"]
        output_values = data["output_values"]
        seeds = data["seeds"]
        start_idx = length(derivatives) + 1
        if start_idx > n_samples
            println("  Already complete! ($n_samples samples)")
            return ADDerivativeAnalysis(dist_param, input_param, derivatives, 
                                        output_values, seeds, param_value)
        end
        println("  Resuming from sample $start_idx")
    else
        println("Collecting $n_samples AD samples for $(dist_param) vs $(input_param)...")
    end
    
    for i in start_idx:n_samples
        seed = base_seed + i * 100
        push!(seeds, seed)
        
        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
        )
        
        buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
        
        deriv, output = compute_distribution_derivative(
            dist_param, input_param, param_value, cfg,
            z_init, ΔE_init, random_vals, buffers
        )
        
        push!(derivatives, deriv)
        push!(output_values, output)
        
        # Save after every sample (progress is never lost!)
        jldsave(save_file; derivatives, output_values, seeds, param_value)
        
        if i % 10 == 0 || i <= 5
            @printf("  Sample %3d: deriv = %.6e, output = %.6e ✓ saved\n", i, deriv, output)
        end
    end
    
    return ADDerivativeAnalysis(dist_param, input_param, derivatives, 
                                output_values, seeds, param_value)
end

function collect_all_ad_derivatives(n_samples::Int, cfg::SimulationConfig, params;
                                    save_dir::String="ad_data")
    results = Dict()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    for dist_param in dist_params
        for input_param in input_params
            key = (dist_param, input_param)
            results[key] = collect_ad_derivatives(
                dist_param, input_param, n_samples, cfg, params; save_dir=save_dir
            )
        end
    end
    
    # Save complete results dictionary
    complete_file = joinpath(save_dir, "complete_results.jld2")
    jldsave(complete_file; results)
    println("\n✓ Complete results saved to: $complete_file")
    
    return results
end

# =============================================================================
# PLOTTING FUNCTIONS
# =============================================================================

function plot_ad_derivative_distributions(results::Dict, filename::String="ad_derivatives_distributions.png")
    ensure_plot_dir()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    fig = Figure(size=(1800, 1400))
    
    row = 1
    for dist_param in dist_params
        col = 1
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]
            
            ax = Axis(fig[row, col],
                     title="∂$(uppercase(string(dist_param)))/∂$(uppercase(string(input_param)))",
                     xlabel="Derivative value",
                     ylabel="Count",
                     titlesize=16)
            
            hist!(ax, res.derivatives, bins=30, color=(:blue, 0.6))
            
            # Add statistics as text
            μ = mean(res.derivatives)
            σ = std(res.derivatives)
            cv = σ / abs(μ) * 100
            
            text!(ax, 0.98, 0.98, 
                  text="μ = $(@sprintf("%.3e", μ))\nσ = $(@sprintf("%.3e", σ))\nCV = $(@sprintf("%.2f", cv))%",
                  align=(:right, :top),
                  space=:relative,
                  fontsize=12)
            
            # Add vertical line at mean
            vlines!(ax, [μ], color=:red, linewidth=2, linestyle=:dash)
            
            col += 1
        end
        row += 1
    end
    
    Label(fig[0, :], "AD Derivative Distributions Across Random Seeds (N=$(length(results[(:std, :voltage)].derivatives)))",
          fontsize=20, font=:bold)
    
    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("\nAD derivative distributions plot saved to: $filepath")
end

function plot_ad_derivative_vs_output(results::Dict, filename::String="ad_derivatives_vs_output.png")
    ensure_plot_dir()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    fig = Figure(size=(1800, 1400))
    
    row = 1
    for dist_param in dist_params
        col = 1
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]
            
            ax = Axis(fig[row, col],
                     title="$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))",
                     xlabel="Output value ($(string(dist_param)))",
                     ylabel="Derivative",
                     titlesize=16)
            
            scatter!(ax, res.output_values, res.derivatives, 
                    color=(:blue, 0.5), markersize=8)
            
            # Add correlation coefficient
            if length(res.derivatives) > 1
                corr = cor(res.output_values, res.derivatives)
                text!(ax, 0.02, 0.98,
                      text="ρ = $(@sprintf("%.3f", corr))",
                      align=(:left, :top),
                      space=:relative,
                      fontsize=14)
            end
            
            col += 1
        end
        row += 1
    end
    
    Label(fig[0, :], "AD Derivatives vs Output Values",
          fontsize=20, font=:bold)
    
    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("AD derivatives vs output plot saved to: $filepath")
end

function plot_ad_derivative_boxplots(results::Dict, filename::String="ad_derivatives_boxplots.png")
    ensure_plot_dir()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    # Organize data for box plots
    fig = Figure(size=(1400, 1000))
    
    # Voltage derivatives
    ax1 = Axis(fig[1, 1],
              title="Derivatives w.r.t. Voltage",
              ylabel="Derivative value",
              xticks=(1:4, ["STD", "MEAN", "SKEW", "KURT"]),
              titlesize=18)
    
    voltage_data = []
    for (i, dist_param) in enumerate(dist_params)
        key = (dist_param, :voltage)
        push!(voltage_data, results[key].derivatives)
    end
    
    boxplot!(ax1, repeat(1:4, inner=length(voltage_data[1])), 
            vcat(voltage_data...), 
            color=:lightblue, strokecolor=:blue, strokewidth=2)
    
    # Energy derivatives
    ax2 = Axis(fig[2, 1],
              title="Derivatives w.r.t. Energy",
              ylabel="Derivative value",
              xticks=(1:4, ["STD", "MEAN", "SKEW", "KURT"]),
              titlesize=18)
    
    energy_data = []
    for (i, dist_param) in enumerate(dist_params)
        key = (dist_param, :energy)
        push!(energy_data, results[key].derivatives)
    end
    
    boxplot!(ax2, repeat(1:4, inner=length(energy_data[1])), 
            vcat(energy_data...), 
            color=:lightcoral, strokecolor=:red, strokewidth=2)
    
    Label(fig[0, :], "AD Derivative Distributions: Box Plots",
          fontsize=20, font=:bold)
    
    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("AD derivative boxplots saved to: $filepath")
end

function plot_ad_coefficient_of_variation(results::Dict, filename::String="ad_derivatives_cv.png")
    ensure_plot_dir()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    fig = Figure(size=(1200, 800))
    
    ax = Axis(fig[1, 1],
             title="Coefficient of Variation of AD Derivatives",
             ylabel="CV (%)",
             xticks=(1:8, ["STD-V", "STD-E", "MEAN-V", "MEAN-E", 
                          "SKEW-V", "SKEW-E", "KURT-V", "KURT-E"]),
             titlesize=18)
    
    cvs = Float64[]
    labels = String[]
    
    for dist_param in dist_params
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]
            
            μ = mean(res.derivatives)
            σ = std(res.derivatives)
            cv = σ / abs(μ) * 100
            
            push!(cvs, cv)
            # FIX: Use proper abbreviations instead of string slicing
            dist_abbrev = string(dist_param) == "std" ? "STD" : 
                         string(dist_param) == "mean" ? "MEAN" :
                         string(dist_param) == "skewness" ? "SKEW" : "KURT"
            input_abbrev = string(input_param)[1:1]  # Just first letter
            push!(labels, "$(dist_abbrev)-$(uppercase(input_abbrev))")
        end
    end
    
    barplot!(ax, 1:8, cvs, color=[:blue, :red, :blue, :red, :blue, :red, :blue, :red],
            strokecolor=:black, strokewidth=1)
    
    # Add horizontal line at 10% CV
    hlines!(ax, [10.0], color=:green, linewidth=2, linestyle=:dash, label="10% CV")
    
    # Rotate x labels for better readability
    ax.xticklabelrotation = π/4
    
    axislegend(ax, position=:rt)
    
    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("AD coefficient of variation plot saved to: $filepath")
end

function plot_ad_derivative_time_series(results::Dict, filename::String="ad_derivatives_timeseries.png")
    ensure_plot_dir()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    fig = Figure(size=(1800, 1400))
    
    row = 1
    for dist_param in dist_params
        col = 1
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]
            
            ax = Axis(fig[row, col],
                     title="$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))",
                     xlabel="Sample index",
                     ylabel="Derivative",
                     titlesize=16)
            
            # Plot derivatives as a time series
            lines!(ax, 1:length(res.derivatives), res.derivatives, 
                  color=:blue, linewidth=1.5)
            scatter!(ax, 1:length(res.derivatives), res.derivatives,
                    color=(:blue, 0.5), markersize=6)
            
            # Add mean line
            μ = mean(res.derivatives)
            hlines!(ax, [μ], color=:red, linewidth=2, linestyle=:dash, label="Mean")
            
            # Add ±σ bands
            σ = std(res.derivatives)
            band!(ax, [1, length(res.derivatives)], 
                 fill(μ - σ, 2), fill(μ + σ, 2),
                 color=(:red, 0.2), label="±1σ")
            
            if row == 1 && col == 1
                axislegend(ax, position=:rb)
            end
            
            col += 1
        end
        row += 1
    end
    
    Label(fig[0, :], "AD Derivatives Across Samples (shows stochastic variation)",
          fontsize=20, font=:bold)
    
    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("AD derivative time series plot saved to: $filepath")
end

function plot_ad_derivative_heatmap(results::Dict, filename::String="ad_derivatives_heatmap.png")
    ensure_plot_dir()
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    fig = Figure(size=(1200, 1000))
    
    # Create matrix of mean derivatives
    mean_matrix = zeros(4, 2)
    std_matrix = zeros(4, 2)
    
    for (i, dist_param) in enumerate(dist_params)
        for (j, input_param) in enumerate(input_params)
            key = (dist_param, input_param)
            res = results[key]
            mean_matrix[i, j] = mean(res.derivatives)
            std_matrix[i, j] = std(res.derivatives)
        end
    end
    
    # Plot mean derivatives
    ax1 = Axis(fig[1, 1],
              title="Mean AD Derivatives",
              xlabel="Input Parameter",
              ylabel="Distribution Parameter",
              xticks=(1:2, ["Voltage", "Energy"]),
              yticks=(1:4, ["STD", "Mean", "Skewness", "Kurtosis"]),
              titlesize=18)
    
    hm1 = heatmap!(ax1, mean_matrix, colormap=:balance)
    Colorbar(fig[1, 2], hm1, label="Derivative value")
    
    # Add text annotations
    for i in 1:4, j in 1:2
        text!(ax1, j, i, text=@sprintf("%.2e", mean_matrix[i, j]),
             align=(:center, :center), color=:white, fontsize=12)
    end
    
    # Plot standard deviations
    ax2 = Axis(fig[2, 1],
              title="Standard Deviation of AD Derivatives",
              xlabel="Input Parameter",
              ylabel="Distribution Parameter",
              xticks=(1:2, ["Voltage", "Energy"]),
              yticks=(1:4, ["STD", "Mean", "Skewness", "Kurtosis"]),
              titlesize=18)
    
    hm2 = heatmap!(ax2, std_matrix, colormap=:viridis)
    Colorbar(fig[2, 2], hm2, label="Standard deviation")
    
    # Add text annotations
    for i in 1:4, j in 1:2
        text!(ax2, j, i, text=@sprintf("%.2e", std_matrix[i, j]),
             align=(:center, :center), color=:white, fontsize=12)
    end
    
    Label(fig[0, :], "AD Derivative Summary Heatmaps",
          fontsize=20, font=:bold)
    
    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("AD derivative heatmap saved to: $filepath")
end

# =============================================================================
# STATISTICAL SUMMARY
# =============================================================================

function print_ad_statistics(results::Dict)
    println("\n" * "="^80)
    println("AD DERIVATIVE STATISTICS SUMMARY")
    println("="^80)
    
    dist_params = [:std, :mean, :skewness, :kurtosis]
    input_params = [:voltage, :energy]
    
    for dist_param in dist_params
        for input_param in input_params
            key = (dist_param, input_param)
            res = results[key]
            
            μ = mean(res.derivatives)
            σ = std(res.derivatives)
            cv = σ / abs(μ) * 100
            min_val = minimum(res.derivatives)
            max_val = maximum(res.derivatives)
            
            println("\n$(uppercase(string(dist_param))) vs $(uppercase(string(input_param))):")
            @printf("  Mean:       %.6e\n", μ)
            @printf("  Std Dev:    %.6e\n", σ)
            @printf("  CV:         %.2f%%\n", cv)
            @printf("  Min:        %.6e\n", min_val)
            @printf("  Max:        %.6e\n", max_val)
            @printf("  Range:      %.6e\n", max_val - min_val)
            
            # Interpretation
            if cv < 5
                println("  → Very stable derivative (CV < 5%)")
            elseif cv < 10
                println("  → Stable derivative (CV < 10%)")
            elseif cv < 20
                println("  → Moderate variability (CV < 20%)")
            else
                println("  → High variability (CV ≥ 20%)")
            end
        end
    end
end

function export_ad_data(results::Dict, filename::String="ad_derivatives_data.txt")
    filepath = joinpath(PLOT_DIR, filename)
    
    open(filepath, "w") do io
        println(io, "AD Derivatives Data Export")
        println(io, "="^80)
        
        dist_params = [:std, :mean, :skewness, :kurtosis]
        input_params = [:voltage, :energy]
        
        for dist_param in dist_params
            for input_param in input_params
                key = (dist_param, input_param)
                res = results[key]
                
                println(io, "\n$(uppercase(string(dist_param))) vs $(uppercase(string(input_param)))")
                println(io, "-"^80)
                println(io, "Sample\tDerivative\tOutput_Value\tSeed")
                
                for i in 1:length(res.derivatives)
                    @printf(io, "%d\t%.12e\t%.12e\t%d\n",
                           i, res.derivatives[i], res.output_values[i], res.seeds[i])
                end
            end
        end
    end
    
    println("\nAD data exported to: $filepath")
end

# =============================================================================
# LOADING SAVED DATA 
# =============================================================================

function load_ad_results(save_dir::String="ad_data")
    """
    Load previously saved AD derivative results.
    """
    complete_file = joinpath(save_dir, "complete_results.jld2")
    
    if !isfile(complete_file)
        error("No saved results found at: $complete_file\nRun the analysis first!")
    end
    
    println("Loading saved results from: $complete_file")
    data = load(complete_file)
    results = data["results"]
    
    println("✓ Loaded $(length(results)) parameter combinations")
    first_key = first(keys(results))
    n_samples = length(results[first_key].derivatives)
    println("  Each with $n_samples samples")
    
    return results
end

# =============================================================================
# MAIN ANALYSIS FUNCTION
# =============================================================================

function run_ad_derivative_analysis(n_samples::Int=100; save_dir::String="ad_data")
    ensure_plot_dir()
    params = setup_params()
    
    println("\n" * "="^80)
    println("AD DERIVATIVE ANALYSIS WITH PROGRESSIVE SAVING")
    println("  Analyzing variability of AD derivatives across random seeds")
    println("  Number of samples: $n_samples")
    println("  Save directory: $save_dir")
    println("="^80)
    
    n_particles = 100000
    n_turns = 2000
    nbins = 128
    
    cfg = SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
        n_turns, true, true, true, true, true, params.σ_E0, n_particles, nbins,
        params.Rs, params.Qr, params.freq_res
    )
    
    # Collect all AD derivatives 
    results = collect_all_ad_derivatives(n_samples, cfg, params; save_dir=save_dir)
    
    # Generate all plots
    println("\n" * "="^80)
    println("GENERATING PLOTS")
    println("="^80)
    
    plot_ad_derivative_distributions(results)
    # plot_ad_derivative_vs_output(results)
    # plot_ad_derivative_boxplots(results)
    plot_ad_coefficient_of_variation(results)
    plot_ad_derivative_time_series(results)
    plot_ad_derivative_heatmap(results)
    
    # Print statistics
    print_ad_statistics(results)
    
    # Export data
    export_ad_data(results)
    
    println("\n" * "="^80)
    println("AD DERIVATIVE ANALYSIS COMPLETE")
    println("="^80)
    println("\nGenerated:")
    println("  - 6 plot files in: $PLOT_DIR")
    println("  - 1 data export file")
    println("  - Data saved to: $save_dir")

    
    return results
end

# Run with 10 samples
results = run_ad_derivative_analysis(50)