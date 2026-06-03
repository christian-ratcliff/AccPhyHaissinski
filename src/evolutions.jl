# """
#     Evolution engines: instrumented (for diagnostics) and Enzyme-compatible (for AD).

#     Key fix: All Enzyme autodiff calls use Enzyme.Duplicated(buffers, shadow) instead of
#     Enzyme.Const(buffers), allowing tangent propagation through workspace arrays
#     (bin_counts → FFT → convol_result).
# """

# # =============================================================================
# # INSTRUMENTED EVOLUTION (for plotting / diagnostics)
# # =============================================================================

# function evolve_instrumented!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
#                               buffers::EnzymeBuffers{T}, history::SimHistory) where T<:AbstractFloat

#     n_particles = length(z)
#     E0_curr = T(cfg.E0_base)
#     γ0 = E0_curr / T(cfg.mass)
#     β0 = sqrt(T(1) - T(1)/γ0^2)
#     η0 = T(cfg.α_c_base) - T(1)/γ0^2
#     sin_ϕs = sin(T(cfg.ϕs_base))
#     rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     bunch_charge = T(1.72e11) * T(1.60217663e-19)

#     for turn in 1:cfg.n_turns
#         σ_z = std(z)
#         history.sigma_z[turn] = σ_z
#         history.sigma_E[turn] = std(ΔE)
#         history.E0_history[turn] = E0_curr

#         rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

#         if cfg.use_excitation
#             apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
#                                      T(cfg.σ_E0), turn, n_particles)
#         end

#         if cfg.SR_damping
#             apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
#         end

#         if cfg.use_wakefield
#             apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
#                             T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)

#             if turn == cfg.n_turns
#                 history.last_bin_centers .= buffers.bin_centers
#                 history.last_wake_func .= buffers.wake_values
#                 history.last_wake_potential .= buffers.convol_result
#             end
#         end

#         phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
#                        T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

#         rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     end
# end

# # =============================================================================
# # CORE EVOLUTION (For Enzyme AD - returns scalar)
# # =============================================================================

# function longitudinal_evolve_enzyme!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
#                                     buffers::EnzymeBuffers{T}) where T<:AbstractFloat

#     n_particles = length(z)
#     E0_curr = T(cfg.E0_base)
#     γ0 = E0_curr / T(cfg.mass)
#     β0 = sqrt(T(1) - T(1)/γ0^2)
#     η0 = T(cfg.α_c_base) - T(1)/γ0^2
#     sin_ϕs = sin(T(cfg.ϕs_base))
#     rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     bunch_charge = T(1.72e11) * T(1.60217663e-19)

#     for turn in 1:cfg.n_turns
#         σ_z = compute_std_enzyme(z)

#         rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

#         if cfg.use_excitation
#             apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
#                                      T(cfg.σ_E0), turn, n_particles)
#         end

#         if cfg.SR_damping
#             apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
#         end

#         if cfg.use_wakefield
#             apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
#                             T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
#         end

#         phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
#                        T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

#         rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     end

#     return compute_std_enzyme(ΔE) / T(1e6)  # Return σ_E in MeV
# end

# # =============================================================================
# # ENZYME WRAPPER FUNCTIONS
# # =============================================================================

# function run_enzyme_forward_voltage(voltage::Float64, cfg::SimulationConfig,
#                                     z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                     random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_forward_energy(E0::Float64, cfg::SimulationConfig,
#                                    z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                    random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_multiparam_wrapper(param_vec::Vector{Float64},
#                                        z_init::Vector{Float64},
#                                        ΔE_init::Vector{Float64},
#                                        cfg::SimulationConfig,
#                                        buffers::EnzymeBuffers{Float64})

#     voltage  = param_vec[1]
#     E0_val   = length(param_vec) >= 2 ? param_vec[2] : cfg.E0_base
#     phis_val = length(param_vec) >= 3 ? param_vec[3] : cfg.ϕs_base
#     alph_val = length(param_vec) >= 4 ? param_vec[4] : cfg.α_c_base
#     rad_val  = length(param_vec) >= 5 ? param_vec[5] : cfg.radius_base

#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     cfg_mod = SimulationConfig(
#         E0_val, cfg.mass, voltage, cfg.harmonic,
#         rad_val, cfg.pipe_radius, alph_val, phis_val,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
# end

# # =============================================================================
# # EVOLUTION FUNCTIONS FOR DIFFERENT DISTRIBUTION PARAMETERS
# # =============================================================================

# function longitudinal_evolve_mean!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
#                                    buffers::EnzymeBuffers{T}) where T<:AbstractFloat
#     n_particles = length(z)
#     E0_curr = T(cfg.E0_base)
#     γ0 = E0_curr / T(cfg.mass)
#     β0 = sqrt(T(1) - T(1)/γ0^2)
#     η0 = T(cfg.α_c_base) - T(1)/γ0^2
#     sin_ϕs = sin(T(cfg.ϕs_base))
#     rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     bunch_charge = T(1.72e11) * T(1.60217663e-19)

#     for turn in 1:cfg.n_turns
#         σ_z = compute_std_enzyme(z)

#         rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

#         if cfg.use_excitation
#             apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
#                                      T(cfg.σ_E0), turn, n_particles)
#         end

#         if cfg.SR_damping
#             apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
#         end

#         if cfg.use_wakefield
#             apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
#                             T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
#         end

#         phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
#                        T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

#         rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     end

#     return compute_mean_enzyme(ΔE) / T(1e6)
# end

# function longitudinal_evolve_skewness!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
#                                        buffers::EnzymeBuffers{T}) where T<:AbstractFloat
#     n_particles = length(z)
#     E0_curr = T(cfg.E0_base)
#     γ0 = E0_curr / T(cfg.mass)
#     β0 = sqrt(T(1) - T(1)/γ0^2)
#     η0 = T(cfg.α_c_base) - T(1)/γ0^2
#     sin_ϕs = sin(T(cfg.ϕs_base))
#     rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     bunch_charge = T(1.72e11) * T(1.60217663e-19)

#     for turn in 1:cfg.n_turns
#         σ_z = compute_std_enzyme(z)

#         rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

#         if cfg.use_excitation
#             apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
#                                      T(cfg.σ_E0), turn, n_particles)
#         end

#         if cfg.SR_damping
#             apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
#         end

#         if cfg.use_wakefield
#             apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
#                             T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
#         end

#         phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
#                        T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

#         rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     end

#     return compute_skewness_enzyme(ΔE)
# end

# function longitudinal_evolve_kurtosis!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
#                                        buffers::EnzymeBuffers{T}) where T<:AbstractFloat
#     n_particles = length(z)
#     E0_curr = T(cfg.E0_base)
#     γ0 = E0_curr / T(cfg.mass)
#     β0 = sqrt(T(1) - T(1)/γ0^2)
#     η0 = T(cfg.α_c_base) - T(1)/γ0^2
#     sin_ϕs = sin(T(cfg.ϕs_base))
#     rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     bunch_charge = T(1.72e11) * T(1.60217663e-19)

#     for turn in 1:cfg.n_turns
#         σ_z = compute_std_enzyme(z)

#         rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

#         if cfg.use_excitation
#             apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
#                                      T(cfg.σ_E0), turn, n_particles)
#         end

#         if cfg.SR_damping
#             apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
#         end

#         if cfg.use_wakefield
#             apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
#                             T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
#         end

#         phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
#                        T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

#         rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
#     end

#     return compute_kurtosis_enzyme(ΔE)
# end

# # =============================================================================
# # DERIVATIVE COMPUTATION (FIXED: uses Duplicated buffers)
# # =============================================================================

# """
#     compute_enzyme_derivative(param_type, param_value, cfg, z_init, ΔE_init, random_vals, buffers; shadow=nothing)

# Compute forward-mode AD derivative via Enzyme. Uses `Enzyme.Duplicated(buffers, shadow)`
# to allow tangent propagation through workspace arrays (critical for wakefield).

# If `shadow` is not provided, one is created automatically.
# """
# function compute_enzyme_derivative(param_type::Symbol, param_value::Float64, cfg::SimulationConfig,
#                                    z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                    random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
#                                    shadow::Union{Nothing,EnzymeBuffers{Float64}}=nothing)
#     if shadow === nothing
#         shadow = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     end
#     zero_shadow!(shadow)

#     if param_type == :voltage
#         result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, run_enzyme_forward_voltage,
#                                  Enzyme.Duplicated(param_value, 1.0),
#                                  Enzyme.Const(cfg), Enzyme.Const(z_init),
#                                  Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
#                                  Enzyme.Duplicated(buffers, shadow))
#         return result[1], result[2]
#     elseif param_type == :energy
#         result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, run_enzyme_forward_energy,
#                                  Enzyme.Duplicated(param_value, 1.0),
#                                  Enzyme.Const(cfg), Enzyme.Const(z_init),
#                                  Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
#                                  Enzyme.Duplicated(buffers, shadow))
#         return result[1], result[2]
#     else
#         error("Unknown param_type: $param_type. Use :voltage or :energy")
#     end
# end

# function finite_diff_derivative(param_type::Symbol, param_value::Float64, cfg::SimulationConfig,
#                                 z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                 random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
#                                 rel_ε::Float64=1e-6)
#     run_fn = param_type == :voltage ? run_enzyme_forward_voltage : run_enzyme_forward_energy
#     ε = abs(param_value) * rel_ε

#     buffers_plus = create_enzyme_buffers(length(z_init), cfg.n_turns, cfg.nbins)
#     f_plus = run_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buffers_plus)

#     buffers_minus = create_enzyme_buffers(length(z_init), cfg.n_turns, cfg.nbins)
#     f_minus = run_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buffers_minus)

#     return (f_plus - f_minus) / (2ε)
# end

# # =============================================================================
# # CONVENIENCE AD / FD HELPERS (for convergence studies)
# # =============================================================================

# """
#     ad_derivative(forward_fn, param_value, cfg, z_init, ΔE_init, random_vals, buffers, shadow)

# Compute AD derivative for any forward function using Duplicated buffers.
# `shadow` is zeroed before each call.  Returns (derivative, primal).
# """
# function ad_derivative(forward_fn::F, param_value::Float64, cfg::SimulationConfig,
#                        z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                        random_vals::Vector{Float64},
#                        buffers::EnzymeBuffers{Float64},
#                        shadow::EnzymeBuffers{Float64}) where F
#     zero_shadow!(shadow)
#     result = Enzyme.autodiff(
#         Enzyme.ForwardWithPrimal, forward_fn,
#         Enzyme.Duplicated(param_value, 1.0),
#         Enzyme.Const(cfg),
#         Enzyme.Const(z_init),
#         Enzyme.Const(ΔE_init),
#         Enzyme.Const(random_vals),
#         Enzyme.Duplicated(buffers, shadow)
#     )
#     return result[1], result[2]
# end

# """
#     fd_derivative(forward_fn, param_value, cfg, z_init, ΔE_init, random_vals; rel_ε=1e-6)

# Central finite difference derivative for any forward function.
# Creates fresh buffers for each evaluation to avoid state contamination.
# """
# function fd_derivative(forward_fn::F, param_value::Float64, cfg::SimulationConfig,
#                        z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                        random_vals::Vector{Float64};
#                        rel_ε::Float64=1e-6) where F
#     ε = abs(param_value) * rel_ε

#     buf_p = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     f_plus = forward_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buf_p)

#     buf_m = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     f_minus = forward_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buf_m)

#     return (f_plus - f_minus) / (2ε)
# end

# # =============================================================================
# # WRAPPER FUNCTIONS FOR DISTRIBUTION PARAMETERS
# # =============================================================================

# function run_enzyme_forward_mean_voltage(voltage::Float64, cfg::SimulationConfig,
#                                          z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                          random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_mean!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_forward_mean_energy(E0::Float64, cfg::SimulationConfig,
#                                         z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                         random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_mean!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_forward_skewness_voltage(voltage::Float64, cfg::SimulationConfig,
#                                              z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                              random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_skewness!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_forward_skewness_energy(E0::Float64, cfg::SimulationConfig,
#                                             z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                             random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_skewness!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_forward_kurtosis_voltage(voltage::Float64, cfg::SimulationConfig,
#                                              z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                              random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_kurtosis!(z, ΔE, cfg_mod, buffers)
# end

# function run_enzyme_forward_kurtosis_energy(E0::Float64, cfg::SimulationConfig,
#                                             z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                             random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
#     n = length(z_init)
#     z = Vector{Float64}(undef, n)
#     ΔE = Vector{Float64}(undef, n)
#     @inbounds for i in 1:n
#         z[i] = z_init[i]
#         ΔE[i] = ΔE_init[i]
#     end

#     buffers.random_buffer .= random_vals

#     cfg_mod = SimulationConfig(
#         E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
#         cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
#         cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
#         cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
#         cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
#     )

#     return longitudinal_evolve_kurtosis!(z, ΔE, cfg_mod, buffers)
# end

# # =============================================================================
# # DERIVATIVE COMPUTATION FOR DISTRIBUTION PARAMETERS (FIXED: Duplicated buffers)
# # =============================================================================

# """
#     compute_distribution_derivative(dist_param, input_param, param_value, cfg, z_init, ΔE_init, random_vals, buffers; shadow=nothing)

# Compute forward-mode AD derivative of a distribution parameter (std, mean, skewness, kurtosis)
# w.r.t. an input parameter (voltage, energy).

# Uses `Enzyme.Duplicated(buffers, shadow)` for correct tangent propagation through
# the wakefield FFT pipeline.
# """
# function compute_distribution_derivative(dist_param::Symbol, input_param::Symbol,
#                                         param_value::Float64, cfg::SimulationConfig,
#                                         z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                         random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
#                                         shadow::Union{Nothing,EnzymeBuffers{Float64}}=nothing)
#     if shadow === nothing
#         shadow = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     end
#     zero_shadow!(shadow)

#     # Select forward function
#     forward_fn = nothing
#     if dist_param == :std
#         forward_fn = input_param == :voltage ? run_enzyme_forward_voltage : run_enzyme_forward_energy
#     elseif dist_param == :mean
#         forward_fn = input_param == :voltage ? run_enzyme_forward_mean_voltage : run_enzyme_forward_mean_energy
#     elseif dist_param == :skewness
#         forward_fn = input_param == :voltage ? run_enzyme_forward_skewness_voltage : run_enzyme_forward_skewness_energy
#     elseif dist_param == :kurtosis
#         forward_fn = input_param == :voltage ? run_enzyme_forward_kurtosis_voltage : run_enzyme_forward_kurtosis_energy
#     else
#         error("Unknown dist_param: $dist_param")
#     end

#     result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, forward_fn,
#                              Enzyme.Duplicated(param_value, 1.0),
#                              Enzyme.Const(cfg), Enzyme.Const(z_init),
#                              Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
#                              Enzyme.Duplicated(buffers, shadow))
#     return result[1], result[2]
# end

# function finite_diff_distribution_derivative(dist_param::Symbol, input_param::Symbol,
#                                             param_value::Float64, cfg::SimulationConfig,
#                                             z_init::Vector{Float64}, ΔE_init::Vector{Float64},
#                                             random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
#                                             rel_ε::Float64=1e-6)

#     run_fn = nothing
#     if dist_param == :std
#         run_fn = input_param == :voltage ? run_enzyme_forward_voltage : run_enzyme_forward_energy
#     elseif dist_param == :mean
#         run_fn = input_param == :voltage ? run_enzyme_forward_mean_voltage : run_enzyme_forward_mean_energy
#     elseif dist_param == :skewness
#         run_fn = input_param == :voltage ? run_enzyme_forward_skewness_voltage : run_enzyme_forward_skewness_energy
#     elseif dist_param == :kurtosis
#         run_fn = input_param == :voltage ? run_enzyme_forward_kurtosis_voltage : run_enzyme_forward_kurtosis_energy
#     else
#         error("Unknown dist_param: $dist_param")
#     end

#     ε = abs(param_value) * rel_ε

#     buffers_plus = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     f_plus = run_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buffers_plus)

#     buffers_minus = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
#     f_minus = run_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buffers_minus)

#     return (f_plus - f_minus) / (2ε)
# end


"""
    Evolution engines: instrumented (for diagnostics) and Enzyme-compatible (for AD).

    Key fix: All Enzyme autodiff calls use Enzyme.Duplicated(buffers, shadow) instead of
    Enzyme.Const(buffers), allowing tangent propagation through workspace arrays
    (bin_counts → FFT → convol_result).

    New in this version:
    - bunch_charge derived from cfg.n_bunch (no longer hardcoded)
    - Forward wrappers for peak_current and rf_frequency as differentiable parameters
    - Extended compute_enzyme_derivative / compute_distribution_derivative for all param types
"""

# =============================================================================
# HELPER: compute bunch_charge from config
# =============================================================================
@inline _bunch_charge(cfg::SimulationConfig, ::Type{T}) where T = T(cfg.n_bunch) * T(E_CHARGE)

# =============================================================================
# INSTRUMENTED EVOLUTION (for plotting / diagnostics)
# =============================================================================

function evolve_instrumented!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
                              buffers::EnzymeBuffers{T}, history::SimHistory) where T<:AbstractFloat

    n_particles = length(z)
    E0_curr = T(cfg.E0_base)
    γ0 = E0_curr / T(cfg.mass)
    β0 = sqrt(T(1) - T(1)/γ0^2)
    η0 = T(cfg.α_c_base) - T(1)/γ0^2
    sin_ϕs = sin(T(cfg.ϕs_base))
    rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    bunch_charge = _bunch_charge(cfg, T)

    for turn in 1:cfg.n_turns
        σ_z = std(z)
        history.sigma_z[turn] = σ_z
        history.sigma_E[turn] = std(ΔE)
        history.E0_history[turn] = E0_curr

        rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

        if cfg.use_excitation
            apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
                                     T(cfg.σ_E0), turn, n_particles)
        end

        if cfg.SR_damping
            apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
        end

        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                            T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)

            if turn == cfg.n_turns
                history.last_bin_centers .= buffers.bin_centers
                history.last_wake_func .= buffers.wake_values
                history.last_wake_potential .= buffers.convol_result
            end
        end

        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
                       T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end
end

# =============================================================================
# CORE EVOLUTION (For Enzyme AD - returns scalar)
# =============================================================================

function longitudinal_evolve_enzyme!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
                                    buffers::EnzymeBuffers{T}) where T<:AbstractFloat

    n_particles = length(z)
    E0_curr = T(cfg.E0_base)
    γ0 = E0_curr / T(cfg.mass)
    β0 = sqrt(T(1) - T(1)/γ0^2)
    η0 = T(cfg.α_c_base) - T(1)/γ0^2
    sin_ϕs = sin(T(cfg.ϕs_base))
    rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    bunch_charge = _bunch_charge(cfg, T)

    for turn in 1:cfg.n_turns
        σ_z = compute_std_enzyme(z)

        rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

        if cfg.use_excitation
            apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
                                     T(cfg.σ_E0), turn, n_particles)
        end

        if cfg.SR_damping
            apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
        end

        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                            T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
        end

        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
                       T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end

    return compute_std_enzyme(ΔE) / T(1e6)  # Return σ_E in MeV
end

# =============================================================================
# ENZYME WRAPPER FUNCTIONS — VOLTAGE & ENERGY (original)
# =============================================================================

function run_enzyme_forward_voltage(voltage::Float64, cfg::SimulationConfig,
                                    z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                    random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        z[i] = z_init[i]
        ΔE[i] = ΔE_init[i]
    end

    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(
        cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res,
        cfg.n_bunch
    )

    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_energy(E0::Float64, cfg::SimulationConfig,
                                   z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                   random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        z[i] = z_init[i]
        ΔE[i] = ΔE_init[i]
    end

    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(
        E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res,
        cfg.n_bunch
    )

    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# ENZYME WRAPPER FUNCTIONS — PEAK CURRENT
# =============================================================================

"""
    run_enzyme_forward_peak_current(I_peak, cfg, z_init, ΔE_init, random_vals, buffers)

Forward pass with peak current [A] as the differentiable parameter.
Converts I_peak → n_bunch using the initial σ_z and β from the config,
then runs the simulation.
"""
function run_enzyme_forward_peak_current(I_peak::Float64, cfg::SimulationConfig,
                                         z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                         random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        z[i] = z_init[i]
        ΔE[i] = ΔE_init[i]
    end

    buffers.random_buffer .= random_vals

    # Convert peak current → n_bunch using initial bunch length
    σ_z0 = compute_std_enzyme(z)
    β0 = sqrt(1.0 - (cfg.mass / cfg.E0_base)^2)
    n_bunch_val = I_peak * sqrt(2π) * σ_z0 / (β0 * SPEED_LIGHT)

    cfg_mod = SimulationConfig(
        cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res,
        n_bunch_val
    )

    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# ENZYME WRAPPER FUNCTIONS — RF FREQUENCY
# =============================================================================

"""
    run_enzyme_forward_rf_freq(freq_rf, cfg, z_init, ΔE_init, random_vals, buffers)

Forward pass with RF frequency [Hz] as the differentiable parameter.
"""
function run_enzyme_forward_rf_freq(freq_rf::Float64, cfg::SimulationConfig,
                                    z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                    random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        z[i] = z_init[i]
        ΔE[i] = ΔE_init[i]
    end

    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(
        cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        freq_rf, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res,
        cfg.n_bunch
    )

    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# MULTI-PARAMETER WRAPPER (updated with n_bunch, freq_rf, peak_current)
# =============================================================================

function run_enzyme_multiparam_wrapper(param_vec::Vector{Float64},
                                       z_init::Vector{Float64},
                                       ΔE_init::Vector{Float64},
                                       cfg::SimulationConfig,
                                       buffers::EnzymeBuffers{Float64})

    voltage  = param_vec[1]
    E0_val   = length(param_vec) >= 2 ? param_vec[2] : cfg.E0_base
    phis_val = length(param_vec) >= 3 ? param_vec[3] : cfg.ϕs_base
    alph_val = length(param_vec) >= 4 ? param_vec[4] : cfg.α_c_base
    rad_val  = length(param_vec) >= 5 ? param_vec[5] : cfg.radius_base
    nb_val   = length(param_vec) >= 6 ? param_vec[6] : cfg.n_bunch
    frf_val  = length(param_vec) >= 7 ? param_vec[7] : cfg.freq_rf_base

    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        z[i] = z_init[i]
        ΔE[i] = ΔE_init[i]
    end

    cfg_mod = SimulationConfig(
        E0_val, cfg.mass, voltage, cfg.harmonic,
        rad_val, cfg.pipe_radius, alph_val, phis_val,
        frf_val, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res,
        nb_val
    )

    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# EVOLUTION FUNCTIONS FOR DIFFERENT DISTRIBUTION PARAMETERS
# =============================================================================

function longitudinal_evolve_mean!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
                                   buffers::EnzymeBuffers{T}) where T<:AbstractFloat
    n_particles = length(z)
    E0_curr = T(cfg.E0_base)
    γ0 = E0_curr / T(cfg.mass)
    β0 = sqrt(T(1) - T(1)/γ0^2)
    η0 = T(cfg.α_c_base) - T(1)/γ0^2
    sin_ϕs = sin(T(cfg.ϕs_base))
    rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    bunch_charge = _bunch_charge(cfg, T)

    for turn in 1:cfg.n_turns
        σ_z = compute_std_enzyme(z)

        rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

        if cfg.use_excitation
            apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
                                     T(cfg.σ_E0), turn, n_particles)
        end

        if cfg.SR_damping
            apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
        end

        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                            T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
        end

        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
                       T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end

    return compute_mean_enzyme(ΔE) / T(1e6)
end

function longitudinal_evolve_skewness!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
                                       buffers::EnzymeBuffers{T}) where T<:AbstractFloat
    n_particles = length(z)
    E0_curr = T(cfg.E0_base)
    γ0 = E0_curr / T(cfg.mass)
    β0 = sqrt(T(1) - T(1)/γ0^2)
    η0 = T(cfg.α_c_base) - T(1)/γ0^2
    sin_ϕs = sin(T(cfg.ϕs_base))
    rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    bunch_charge = _bunch_charge(cfg, T)

    for turn in 1:cfg.n_turns
        σ_z = compute_std_enzyme(z)

        rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

        if cfg.use_excitation
            apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
                                     T(cfg.σ_E0), turn, n_particles)
        end

        if cfg.SR_damping
            apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
        end

        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                            T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
        end

        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
                       T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end

    return compute_skewness_enzyme(ΔE)
end

function longitudinal_evolve_kurtosis!(z::Vector{T}, ΔE::Vector{T}, cfg::SimulationConfig,
                                       buffers::EnzymeBuffers{T}) where T<:AbstractFloat
    n_particles = length(z)
    E0_curr = T(cfg.E0_base)
    γ0 = E0_curr / T(cfg.mass)
    β0 = sqrt(T(1) - T(1)/γ0^2)
    η0 = T(cfg.α_c_base) - T(1)/γ0^2
    sin_ϕs = sin(T(cfg.ϕs_base))
    rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    bunch_charge = _bunch_charge(cfg, T)

    for turn in 1:cfg.n_turns
        σ_z = compute_std_enzyme(z)

        rf_kick!(z, ΔE, rf_factor, T(cfg.ϕs_base), T(cfg.voltage_base), sin_ϕs)

        if cfg.use_excitation
            apply_quantum_excitation!(ΔE, buffers, E0_curr, T(cfg.radius_base),
                                     T(cfg.σ_E0), turn, n_particles)
        end

        if cfg.SR_damping
            apply_sr_damping!(ΔE, E0_curr, T(cfg.radius_base))
        end

        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                            T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
        end

        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor,
                       T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)

        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end

    return compute_kurtosis_enzyme(ΔE)
end

# =============================================================================
# DISTRIBUTION-PARAM WRAPPERS FOR PEAK CURRENT
# =============================================================================

function run_enzyme_forward_mean_peak_current(I_peak::Float64, cfg::SimulationConfig,
                                              z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                              random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    σ_z0 = compute_std_enzyme(z)
    β0 = sqrt(1.0 - (cfg.mass / cfg.E0_base)^2)
    nb = I_peak * sqrt(2π) * σ_z0 / (β0 * SPEED_LIGHT)

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, nb)
    return longitudinal_evolve_mean!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_skewness_peak_current(I_peak::Float64, cfg::SimulationConfig,
                                                   z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                                   random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    σ_z0 = compute_std_enzyme(z)
    β0 = sqrt(1.0 - (cfg.mass / cfg.E0_base)^2)
    nb = I_peak * sqrt(2π) * σ_z0 / (β0 * SPEED_LIGHT)

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, nb)
    return longitudinal_evolve_skewness!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_kurtosis_peak_current(I_peak::Float64, cfg::SimulationConfig,
                                                   z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                                   random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    σ_z0 = compute_std_enzyme(z)
    β0 = sqrt(1.0 - (cfg.mass / cfg.E0_base)^2)
    nb = I_peak * sqrt(2π) * σ_z0 / (β0 * SPEED_LIGHT)

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, nb)
    return longitudinal_evolve_kurtosis!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# DISTRIBUTION-PARAM WRAPPERS FOR RF FREQUENCY
# =============================================================================

function run_enzyme_forward_mean_rf_freq(freq_rf::Float64, cfg::SimulationConfig,
                                         z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                         random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        freq_rf, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_mean!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_skewness_rf_freq(freq_rf::Float64, cfg::SimulationConfig,
                                              z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                              random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        freq_rf, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_skewness!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_kurtosis_rf_freq(freq_rf::Float64, cfg::SimulationConfig,
                                              z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                              random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        freq_rf, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_kurtosis!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# WRAPPERS FOR EXISTING VOLTAGE/ENERGY MEAN, SKEWNESS, KURTOSIS (unchanged logic)
# =============================================================================

function run_enzyme_forward_mean_voltage(voltage::Float64, cfg::SimulationConfig,
                                         z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                         random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_mean!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_mean_energy(E0::Float64, cfg::SimulationConfig,
                                        z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                        random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_mean!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_skewness_voltage(voltage::Float64, cfg::SimulationConfig,
                                             z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                             random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_skewness!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_skewness_energy(E0::Float64, cfg::SimulationConfig,
                                            z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                            random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_skewness!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_kurtosis_voltage(voltage::Float64, cfg::SimulationConfig,
                                             z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                             random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_kurtosis!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_forward_kurtosis_energy(E0::Float64, cfg::SimulationConfig,
                                            z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                            random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    n = length(z_init)
    z = Vector{Float64}(undef, n)
    ΔE = Vector{Float64}(undef, n)
    @inbounds for i in 1:n; z[i] = z_init[i]; ΔE[i] = ΔE_init[i]; end
    buffers.random_buffer .= random_vals

    cfg_mod = SimulationConfig(E0, cfg.mass, cfg.voltage_base, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res, cfg.n_bunch)
    return longitudinal_evolve_kurtosis!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# FORWARD-FUNCTION LOOKUP TABLE
# =============================================================================

"""
    _get_forward_fn(dist_param, input_param)

Return the correct forward wrapper for a given (distribution parameter, input parameter)
combination.  Supports all 4 dist params × 4 input params = 16 combinations.
"""
function _get_forward_fn(dist_param::Symbol, input_param::Symbol)
    lookup = Dict(
        # std (σ_E) — the default longitudinal_evolve_enzyme! output
        (:std, :voltage)       => run_enzyme_forward_voltage,
        (:std, :energy)        => run_enzyme_forward_energy,
        (:std, :peak_current)  => run_enzyme_forward_peak_current,
        (:std, :rf_frequency)  => run_enzyme_forward_rf_freq,
        # mean
        (:mean, :voltage)          => run_enzyme_forward_mean_voltage,
        (:mean, :energy)           => run_enzyme_forward_mean_energy,
        (:mean, :peak_current)     => run_enzyme_forward_mean_peak_current,
        (:mean, :rf_frequency)     => run_enzyme_forward_mean_rf_freq,
        # skewness
        (:skewness, :voltage)      => run_enzyme_forward_skewness_voltage,
        (:skewness, :energy)       => run_enzyme_forward_skewness_energy,
        (:skewness, :peak_current) => run_enzyme_forward_skewness_peak_current,
        (:skewness, :rf_frequency) => run_enzyme_forward_skewness_rf_freq,
        # kurtosis
        (:kurtosis, :voltage)      => run_enzyme_forward_kurtosis_voltage,
        (:kurtosis, :energy)       => run_enzyme_forward_kurtosis_energy,
        (:kurtosis, :peak_current) => run_enzyme_forward_kurtosis_peak_current,
        (:kurtosis, :rf_frequency) => run_enzyme_forward_kurtosis_rf_freq,
    )
    fn = get(lookup, (dist_param, input_param), nothing)
    fn === nothing && error("Unknown (dist_param, input_param) = ($dist_param, $input_param)")
    return fn
end

"""
    _get_param_value(input_param, cfg, params)

Retrieve the nominal value for a given input parameter symbol.
Works with either the params named-tuple or the SimulationConfig.
"""
function _get_param_value(input_param::Symbol, cfg::SimulationConfig, params)
    if input_param == :voltage
        return cfg.voltage_base
    elseif input_param == :energy
        return cfg.E0_base
    elseif input_param == :peak_current
        β = compute_β(cfg.E0_base, cfg.mass)
        return n_bunch_to_peak_current(cfg.n_bunch, params.σ_z0, β)
    elseif input_param == :rf_frequency
        return cfg.freq_rf_base
    else
        error("Unknown input_param: $input_param")
    end
end

# =============================================================================
# DERIVATIVE COMPUTATION (FIXED: uses Duplicated buffers)
# =============================================================================

"""
    compute_enzyme_derivative(param_type, param_value, cfg, z_init, ΔE_init, random_vals, buffers; shadow=nothing)

Compute forward-mode AD derivative via Enzyme. Supports param_type ∈
{:voltage, :energy, :peak_current, :rf_frequency}.
"""
function compute_enzyme_derivative(param_type::Symbol, param_value::Float64, cfg::SimulationConfig,
                                   z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                   random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
                                   shadow::Union{Nothing,EnzymeBuffers{Float64}}=nothing)
    if shadow === nothing
        shadow = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    end
    zero_shadow!(shadow)

    run_fn = _get_forward_fn(:std, param_type)

    result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, run_fn,
                             Enzyme.Duplicated(param_value, 1.0),
                             Enzyme.Const(cfg), Enzyme.Const(z_init),
                             Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
                             Enzyme.Duplicated(buffers, shadow))
    return result[1], result[2]
end

function finite_diff_derivative(param_type::Symbol, param_value::Float64, cfg::SimulationConfig,
                                z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
                                rel_ε::Float64=1e-6)
    run_fn = _get_forward_fn(:std, param_type)
    ε = abs(param_value) * rel_ε

    buffers_plus = create_enzyme_buffers(length(z_init), cfg.n_turns, cfg.nbins)
    f_plus = run_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buffers_plus)

    buffers_minus = create_enzyme_buffers(length(z_init), cfg.n_turns, cfg.nbins)
    f_minus = run_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buffers_minus)

    return (f_plus - f_minus) / (2ε)
end

# =============================================================================
# CONVENIENCE AD / FD HELPERS (for convergence studies)
# =============================================================================

"""
    ad_derivative(forward_fn, param_value, cfg, z_init, ΔE_init, random_vals, buffers, shadow)

Compute AD derivative for any forward function using Duplicated buffers.
`shadow` is zeroed before each call.  Returns (derivative, primal).
"""
function ad_derivative(forward_fn::F, param_value::Float64, cfg::SimulationConfig,
                       z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                       random_vals::Vector{Float64},
                       buffers::EnzymeBuffers{Float64},
                       shadow::EnzymeBuffers{Float64}) where F
    zero_shadow!(shadow)
    result = Enzyme.autodiff(
        Enzyme.ForwardWithPrimal, forward_fn,
        Enzyme.Duplicated(param_value, 1.0),
        Enzyme.Const(cfg),
        Enzyme.Const(z_init),
        Enzyme.Const(ΔE_init),
        Enzyme.Const(random_vals),
        Enzyme.Duplicated(buffers, shadow)
    )
    return result[1], result[2]
end

"""
    fd_derivative(forward_fn, param_value, cfg, z_init, ΔE_init, random_vals; rel_ε=1e-6)

Central finite difference derivative for any forward function.
Creates fresh buffers for each evaluation to avoid state contamination.
"""
function fd_derivative(forward_fn::F, param_value::Float64, cfg::SimulationConfig,
                       z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                       random_vals::Vector{Float64};
                       rel_ε::Float64=1e-6) where F
    ε = abs(param_value) * rel_ε

    buf_p = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    f_plus = forward_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buf_p)

    buf_m = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    f_minus = forward_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buf_m)

    return (f_plus - f_minus) / (2ε)
end

# =============================================================================
# DERIVATIVE COMPUTATION FOR DISTRIBUTION PARAMETERS (extended)
# =============================================================================

"""
    compute_distribution_derivative(dist_param, input_param, param_value, cfg, ...)

Compute forward-mode AD derivative of a distribution parameter
(std, mean, skewness, kurtosis) w.r.t. an input parameter
(voltage, energy, peak_current, rf_frequency).
"""
function compute_distribution_derivative(dist_param::Symbol, input_param::Symbol,
                                        param_value::Float64, cfg::SimulationConfig,
                                        z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                        random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
                                        shadow::Union{Nothing,EnzymeBuffers{Float64}}=nothing)
    if shadow === nothing
        shadow = create_shadow_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    end
    zero_shadow!(shadow)

    forward_fn = _get_forward_fn(dist_param, input_param)

    result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, forward_fn,
                             Enzyme.Duplicated(param_value, 1.0),
                             Enzyme.Const(cfg), Enzyme.Const(z_init),
                             Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
                             Enzyme.Duplicated(buffers, shadow))
    return result[1], result[2]
end

function finite_diff_distribution_derivative(dist_param::Symbol, input_param::Symbol,
                                            param_value::Float64, cfg::SimulationConfig,
                                            z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                            random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64};
                                            rel_ε::Float64=1e-6)

    run_fn = _get_forward_fn(dist_param, input_param)
    ε = abs(param_value) * rel_ε

    buffers_plus = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    f_plus = run_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buffers_plus)

    buffers_minus = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    f_minus = run_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buffers_minus)

    return (f_plus - f_minus) / (2ε)
end