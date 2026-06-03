# # """
# #     AccPhyHaissinski

# # Longitudinal beam dynamics simulation with Haissinski equation solving,
# # wakefield effects, synchrotron radiation, and Enzyme-based automatic
# # differentiation for gradient computation.

# # # Key Features
# # - In-place iterative FFT (Enzyme-compatible, allocation-free)
# # - Pre-allocated buffers for zero-allocation hot loops
# # - CIC (Cloud-in-Cell) differentiable histogram for correct AD through wakefields
# # - Resonator wakefield model with FFT-based convolution
# # - Synchrotron radiation damping + quantum excitation
# # - Forward & reverse mode AD via Enzyme.jl
# # - Comprehensive benchmarking & validation suite
# # """
# # module AccPhyHaissinski

# # # External dependencies
# # using Statistics
# # using Random
# # using Printf
# # using Enzyme
# # using CairoMakie
# # using Distributions
# # using LinearAlgebra
# # using BenchmarkTools

# # # Source files (order matters for dependencies)
# # include("constants.jl")
# # include("data_structures.jl")
# # include("utils.jl")
# # include("params.jl")
# # include("synchrotron_radiation.jl")
# # include("quantum_excitation.jl")
# # include("rf_kick.jl")
# # include("phase_advance.jl")
# # include("wakefield.jl")
# # include("evolutions.jl")
# # include("distribution_derivatives.jl")
# # include("benchmarks.jl")
# # include("plotting.jl")

# # # ── Public API ────────────────────────────────────────────────────────────────

# # # Constants
# # export SPEED_LIGHT, MASS_ELECTRON, PLOT_DIR

# # # Data structures
# # export EnzymeBuffers, create_enzyme_buffers, create_shadow_buffers, zero_shadow!
# # export SimulationConfig, SimHistory, create_history

# # # Parameters
# # export setup_params, generate_initial_conditions, make_config

# # # Physics kernels
# # export rf_kick!
# # export phase_advance!
# # export compute_dU_dE, apply_sr_damping!
# # export apply_quantum_excitation!
# # export resonator_wake_at_t, apply_wakefield!

# # # FFT utilities
# # export bitreverse_permute!, fft_inplace!, ifft_inplace!
# # export compute_std_enzyme, compute_mean_enzyme, compute_skewness_enzyme, compute_kurtosis_enzyme

# # # Evolution engines
# # export evolve_instrumented!, longitudinal_evolve_enzyme!
# # export longitudinal_evolve_mean!, longitudinal_evolve_skewness!, longitudinal_evolve_kurtosis!
# # export run_enzyme_forward_voltage, run_enzyme_forward_energy
# # export run_enzyme_forward_mean_voltage, run_enzyme_forward_mean_energy
# # export run_enzyme_forward_skewness_voltage, run_enzyme_forward_skewness_energy
# # export run_enzyme_forward_kurtosis_voltage, run_enzyme_forward_kurtosis_energy
# # export run_enzyme_multiparam_wrapper

# # # Derivative computation
# # export compute_enzyme_derivative, finite_diff_derivative
# # export ad_derivative, fd_derivative
# # export compute_distribution_derivative, finite_diff_distribution_derivative

# # # Distribution derivatives studies
# # export DistributionDerivativeResults
# # export run_distribution_derivative_convergence
# # export run_all_distribution_derivatives_convergence
# # export print_convergence_summary, export_convergence_data
# # export test_single_distribution_derivative

# # # Benchmarks & studies
# # export run_with_diagnostics
# # export run_step_size_study
# # export run_timing_study
# # export run_scaling_study_particles, run_scaling_study_turns
# # export run_single_sample, run_convergence_study
# # export run_multiparameter_benchmark
# # export run_haissinski_validation
# # export print_final_statistics
# # export running_stats, collect_paired_samples

# # # Plotting
# # export ensure_plot_dir
# # export plot_sanity_check
# # export plot_step_size_study
# # export plot_timing_study
# # export plot_scaling_study, plot_scaling_resources
# # export plot_convergence, plot_enzyme_vs_fd
# # export plot_bunch_lengthening, plot_parameter_evolution, plot_wake_diagnostics
# # export plot_multiparam_scaling
# # export plot_ad_fd_convergence, plot_ad_fd_correlation
# # export plot_distribution_derivative_convergence, plot_distribution_derivative_errors
# # export plot_single_derivative_histograms, plot_all_derivatives_comparison

# # end # module

# """
#     AccPhyHaissinski

# Longitudinal beam dynamics simulation with Haissinski equation solving,
# wakefield effects, synchrotron radiation, and Enzyme-based automatic
# differentiation for gradient computation.

# # Key Features
# - In-place iterative FFT (Enzyme-compatible, allocation-free)
# - Pre-allocated buffers for zero-allocation hot loops
# - CIC (Cloud-in-Cell) differentiable histogram for correct AD through wakefields
# - Resonator wakefield model with FFT-based convolution
# - Synchrotron radiation damping + quantum excitation
# - Forward & reverse mode AD via Enzyme.jl
# - Peak current and RF frequency as differentiable input parameters
# - Inverse solver: find inputs from desired beam measurements via AD-powered Newton's method
# - Comprehensive benchmarking & validation suite
# """
# module AccPhyHaissinski

# # External dependencies
# using Statistics
# using Random
# using Printf
# using Enzyme
# using CairoMakie
# using Distributions
# using LinearAlgebra
# using Optim
# using BenchmarkTools

# # Source files (order matters for dependencies)
# include("constants.jl")
# include("data_structures.jl")
# include("utils.jl")
# include("params.jl")
# include("synchrotron_radiation.jl")
# include("quantum_excitation.jl")
# include("rf_kick.jl")
# include("phase_advance.jl")
# include("wakefield.jl")
# include("evolutions.jl")
# include("inverse_solver.jl")
# include("distribution_derivatives.jl")
# include("benchmarks.jl")
# include("plotting.jl")

# # ── Public API ────────────────────────────────────────────────────────────────

# # Constants
# export SPEED_LIGHT, MASS_ELECTRON, E_CHARGE, PLOT_DIR

# # Data structures
# export EnzymeBuffers, create_enzyme_buffers, create_shadow_buffers, zero_shadow!
# export SimulationConfig, SimHistory, create_history

# # Parameters
# export setup_params, generate_initial_conditions, make_config

# # Physics kernels
# export rf_kick!
# export phase_advance!
# export compute_dU_dE, apply_sr_damping!
# export apply_quantum_excitation!
# export resonator_wake_at_t, apply_wakefield!

# # FFT utilities
# export bitreverse_permute!, fft_inplace!, ifft_inplace!
# export compute_std_enzyme, compute_mean_enzyme, compute_skewness_enzyme, compute_kurtosis_enzyme

# # Peak current / RF frequency conversions
# export peak_current_to_n_bunch, n_bunch_to_peak_current
# export bunch_charge_from_n_bunch, compute_β

# # Evolution engines
# export evolve_instrumented!, longitudinal_evolve_enzyme!
# export longitudinal_evolve_mean!, longitudinal_evolve_skewness!, longitudinal_evolve_kurtosis!
# export run_enzyme_forward_voltage, run_enzyme_forward_energy
# export run_enzyme_forward_peak_current, run_enzyme_forward_rf_freq
# export run_enzyme_forward_mean_voltage, run_enzyme_forward_mean_energy
# export run_enzyme_forward_mean_peak_current, run_enzyme_forward_mean_rf_freq
# export run_enzyme_forward_skewness_voltage, run_enzyme_forward_skewness_energy
# export run_enzyme_forward_skewness_peak_current, run_enzyme_forward_skewness_rf_freq
# export run_enzyme_forward_kurtosis_voltage, run_enzyme_forward_kurtosis_energy
# export run_enzyme_forward_kurtosis_peak_current, run_enzyme_forward_kurtosis_rf_freq
# export run_enzyme_multiparam_wrapper

# # Derivative computation
# export compute_enzyme_derivative, finite_diff_derivative
# export ad_derivative, fd_derivative
# export compute_distribution_derivative, finite_diff_distribution_derivative

# # Inverse solver
# export InverseResult
# export inverse_solve, verify_solution
# export sensitivity_report
# export plot_sensitivity, plot_forward_derivatives, plot_inverse_result, plot_verification_summary

# # Distribution derivatives studies
# export DistributionDerivativeResults
# export run_distribution_derivative_convergence
# export run_all_distribution_derivatives_convergence
# export print_convergence_summary, export_convergence_data
# export test_single_distribution_derivative

# # Benchmarks & studies
# export run_with_diagnostics
# export run_step_size_study
# export run_timing_study
# export run_scaling_study_particles, run_scaling_study_turns
# export run_single_sample, run_convergence_study
# export run_multiparameter_benchmark
# export run_haissinski_validation
# export print_final_statistics
# export running_stats, collect_paired_samples

# # Plotting
# export ensure_plot_dir
# export plot_sanity_check
# export plot_step_size_study
# export plot_timing_study
# export plot_scaling_study, plot_scaling_resources
# export plot_convergence, plot_enzyme_vs_fd
# export plot_bunch_lengthening, plot_parameter_evolution, plot_wake_diagnostics
# export plot_multiparam_scaling
# export plot_ad_fd_convergence, plot_ad_fd_correlation
# export plot_distribution_derivative_convergence, plot_distribution_derivative_errors
# export plot_single_derivative_histograms, plot_all_derivatives_comparison

# end # module
"""
    AccPhyHaissinski

Longitudinal beam dynamics simulation with Haissinski equation solving,
wakefield effects, synchrotron radiation, and Enzyme-based automatic
differentiation for gradient computation.

# Key Features
- In-place iterative FFT (Enzyme-compatible, allocation-free)
- Pre-allocated buffers for zero-allocation hot loops
- CIC (Cloud-in-Cell) differentiable histogram for correct AD through wakefields
- Resonator wakefield model with FFT-based convolution
- Synchrotron radiation damping + quantum excitation
- Forward & reverse mode AD via Enzyme.jl
- Peak current and RF frequency as differentiable input parameters
- Inverse solver: find inputs from desired beam measurements via AD-powered Newton's method
- Comprehensive benchmarking & validation suite
"""
module AccPhyHaissinski

# External dependencies
using Statistics
using Random
using Printf
using Enzyme
using CairoMakie
using Distributions
using LinearAlgebra
using BenchmarkTools

# Source files (order matters for dependencies)
include("constants.jl")
include("data_structures.jl")
include("utils.jl")
include("params.jl")
include("synchrotron_radiation.jl")
include("quantum_excitation.jl")
include("rf_kick.jl")
include("phase_advance.jl")
include("wakefield.jl")
include("evolutions.jl")
include("inverse_solver.jl")
include("distribution_derivatives.jl")
include("benchmarks.jl")
include("plotting.jl")

# ── Public API ────────────────────────────────────────────────────────────────

# Constants
export SPEED_LIGHT, MASS_ELECTRON, E_CHARGE, PLOT_DIR, set_plot_dir!

# Data structures
export EnzymeBuffers, create_enzyme_buffers, create_shadow_buffers, zero_shadow!
export SimulationConfig, SimHistory, create_history

# Parameters
export setup_params, generate_initial_conditions, make_config

# Physics kernels
export rf_kick!
export phase_advance!
export compute_dU_dE, apply_sr_damping!
export apply_quantum_excitation!
export resonator_wake_at_t, apply_wakefield!

# FFT utilities
export bitreverse_permute!, fft_inplace!, ifft_inplace!
export compute_std_enzyme, compute_mean_enzyme, compute_skewness_enzyme, compute_kurtosis_enzyme

# Peak current / RF frequency conversions
export peak_current_to_n_bunch, n_bunch_to_peak_current
export bunch_charge_from_n_bunch, compute_β

# Evolution engines
export evolve_instrumented!, longitudinal_evolve_enzyme!
export longitudinal_evolve_mean!, longitudinal_evolve_skewness!, longitudinal_evolve_kurtosis!
export run_enzyme_forward_voltage, run_enzyme_forward_energy
export run_enzyme_forward_peak_current, run_enzyme_forward_rf_freq
export run_enzyme_forward_mean_voltage, run_enzyme_forward_mean_energy
export run_enzyme_forward_mean_peak_current, run_enzyme_forward_mean_rf_freq
export run_enzyme_forward_skewness_voltage, run_enzyme_forward_skewness_energy
export run_enzyme_forward_skewness_peak_current, run_enzyme_forward_skewness_rf_freq
export run_enzyme_forward_kurtosis_voltage, run_enzyme_forward_kurtosis_energy
export run_enzyme_forward_kurtosis_peak_current, run_enzyme_forward_kurtosis_rf_freq
export run_enzyme_multiparam_wrapper

# Derivative computation
export compute_enzyme_derivative, finite_diff_derivative
export ad_derivative, fd_derivative
export compute_distribution_derivative, finite_diff_distribution_derivative

# Inverse solver
export InverseResult
export inverse_solve
export sensitivity_report
export plot_sensitivity, plot_forward_derivatives, plot_scaling_comparison

# Distribution derivatives studies
export DistributionDerivativeResults
export run_distribution_derivative_convergence
export run_all_distribution_derivatives_convergence
export print_convergence_summary, export_convergence_data
export test_single_distribution_derivative

# Benchmarks & studies
export run_with_diagnostics
export run_step_size_study
export run_timing_study
export run_scaling_study_particles, run_scaling_study_turns
export run_single_sample, run_convergence_study
export run_multiparameter_benchmark
export run_haissinski_validation
export print_final_statistics
export running_stats, collect_paired_samples

# Plotting
export ensure_plot_dir
export plot_sanity_check
export plot_step_size_study
export plot_timing_study
export plot_scaling_study, plot_scaling_resources
export plot_convergence, plot_enzyme_vs_fd
export plot_bunch_lengthening, plot_parameter_evolution, plot_wake_diagnostics
export plot_multiparam_scaling
export plot_ad_fd_convergence, plot_ad_fd_correlation
export plot_distribution_derivative_convergence, plot_distribution_derivative_errors
export plot_single_derivative_histograms, plot_all_derivatives_comparison

end # module