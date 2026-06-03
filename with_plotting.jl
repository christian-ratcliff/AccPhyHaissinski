using Statistics
using Random
using Printf
using Enzyme
using CairoMakie
using Distributions
using LinearAlgebra
using BenchmarkTools

const PLOT_DIR = "haissinski_results"
const SPEED_LIGHT = 299792458.0
const MASS_ELECTRON = 0.51099895e6 # eV

# =============================================================================
# 1. IN-PLACE ITERATIVE FFT (Enzyme-compatible, allocation-free)
# =============================================================================

"""
Bit-reversal permutation for FFT
"""
function bitreverse_permute!(x::Vector{Complex{T}}, workspace::Vector{Int}) where T
    n = length(x)
    bits = trailing_zeros(n)
    
    @inbounds for i in 0:(n-1)
        j = 0
        for k in 0:(bits-1)
            j |= ((i >> k) & 1) << (bits - 1 - k)
        end
        workspace[i+1] = j + 1
    end
    
    @inbounds for i in 1:n
        j = workspace[i]
        if i < j
            x[i], x[j] = x[j], x[i]
        end
    end
end

"""
In-place Cooley-Tukey FFT (iterative, no allocations)
Enzyme can differentiate through this because it's pure Julia
"""
function fft_inplace!(x::Vector{Complex{T}}, bitrev_workspace::Vector{Int}) where T
    n = length(x)
    
    # Bit-reversal permutation
    bitreverse_permute!(x, bitrev_workspace)
    
    # Cooley-Tukey FFT
    len = 2
    while len <= n
        halflen = len ÷ 2
        angle = -T(2π) / T(len)
        
        @inbounds for i in 1:len:n
            w = complex(T(1), T(0))
            wn = complex(cos(angle), sin(angle))
            
            for j in 0:(halflen-1)
                idx_even = i + j
                idx_odd = i + j + halflen
                
                t = w * x[idx_odd]
                u = x[idx_even]
                
                x[idx_even] = u + t
                x[idx_odd] = u - t
                
                w *= wn
            end
        end
        
        len *= 2
    end
    
    return x
end

"""
In-place inverse FFT
"""
function ifft_inplace!(x::Vector{Complex{T}}, bitrev_workspace::Vector{Int}) where T
    n = length(x)
    
    # Conjugate
    @inbounds for i in 1:n
        x[i] = conj(x[i])
    end
    
    # Forward FFT
    fft_inplace!(x, bitrev_workspace)
    
    # Conjugate and scale
    inv_n = T(1) / T(n)
    @inbounds for i in 1:n
        x[i] = conj(x[i]) * inv_n
    end
    
    return x
end

# =============================================================================
# 2. STRUCTS & CONFIGURATION
# =============================================================================

struct EnzymeBuffers{T<:AbstractFloat}
    random_buffer::Vector{T}
    bin_centers::Vector{T}
    bin_counts::Vector{T}
    wake_values::Vector{T}
    convol_result::Vector{T}
    # Pre-allocated FFT buffers (eliminates all allocations in hot loop)
    f_padded::Vector{Complex{T}}
    g_padded::Vector{Complex{T}}
    fft_result::Vector{Complex{T}}
    bitrev_workspace::Vector{Int}
    n_particles::Int
end

function create_enzyme_buffers(n_particles::Int, n_turns::Int, nbins::Int, ::Type{T}=Float64) where T
    pad_n = 2 * nbins
    EnzymeBuffers{T}(
        Vector{T}(undef, n_particles * n_turns),
        Vector{T}(undef, nbins),
        Vector{T}(undef, nbins),
        Vector{T}(undef, nbins),
        Vector{T}(undef, nbins),
        Vector{Complex{T}}(undef, pad_n),     # f_padded
        Vector{Complex{T}}(undef, pad_n),     # g_padded
        Vector{Complex{T}}(undef, pad_n),     # fft_result
        Vector{Int}(undef, pad_n),            # bitrev_workspace
        n_particles
    )
end

struct SimulationConfig
    E0_base::Float64
    mass::Float64
    voltage_base::Float64
    harmonic::Int
    radius_base::Float64
    pipe_radius::Float64 
    α_c_base::Float64
    ϕs_base::Float64
    freq_rf_base::Float64
    n_turns::Int
    use_wakefield::Bool
    update_η::Bool
    update_E0::Bool
    SR_damping::Bool
    use_excitation::Bool
    σ_E0::Float64
    n_particles::Int
    nbins::Int
    Rs::Float64
    Qr::Float64
    freq_res::Float64
end

mutable struct SimHistory
    turn_idx::Vector{Int}
    sigma_z::Vector{Float64}
    sigma_E::Vector{Float64}
    E0_history::Vector{Float64}
    last_bin_centers::Vector{Float64}
    last_wake_func::Vector{Float64}
    last_wake_potential::Vector{Float64}
end

function create_history(n_turns::Int, nbins::Int)
    SimHistory(collect(1:n_turns), zeros(n_turns), zeros(n_turns), zeros(n_turns), 
               zeros(nbins), zeros(nbins), zeros(nbins))
end

# =============================================================================
# 3. PHYSICS KERNELS
# =============================================================================

@inline function resonator_wake_at_t(t::T, Rs::T, Qr::T, wr::T) where T<:AbstractFloat
    if t < zero(T) return zero(T) end
    Qrp = sqrt(max(Qr^2 - T(0.25), T(1e-9)))
    wrp = wr * Qrp / Qr
    return (wr * Rs / Qr) * exp(-wr * t / (T(2) * Qr)) * (cos(wrp * t) - T(0.5) / Qrp * sin(wrp * t))
end

function apply_wakefield!(z::Vector{T}, ΔE::Vector{T}, buffers::EnzymeBuffers{T},
                         Rs::T, Qr::T, freq_res::T, freq_rf::T,
                         bunch_charge::T, σ_z::T, E0::T) where T<:AbstractFloat
    
    nbins = length(buffers.bin_centers)
    wr = T(2π) * freq_res
    
    # 1. Standard Histogram
    z_min, z_max = -T(10.0) * σ_z, T(10.0) * σ_z
    bin_width = (z_max - z_min) / T(nbins)
    inv_bw = T(1)/bin_width
    
    fill!(buffers.bin_counts, zero(T))
    for i in 1:nbins
        buffers.bin_centers[i] = z_min + (T(i) - T(0.5)) * bin_width
    end
    for zi in z
        idx = floor(Int, (zi - z_min) * inv_bw) + 1
        if 1 <= idx <= nbins
            buffers.bin_counts[idx] += T(1) / T(length(z)) 
        end
    end

    # 2. Construct Wake starting exactly at 0 distance
    for i in 1:nbins
        dist = (i - 1) * bin_width 
        t_val = dist / T(SPEED_LIGHT)
        buffers.wake_values[i] = resonator_wake_at_t(t_val, Rs, Qr, wr)
    end

    # 3. LINEAR CONVOLUTION VIA PADDING - USE PRE-ALLOCATED BUFFERS (NO ALLOCATIONS!)
    pad_n = 2 * nbins 
    
    # Zero out padding buffers (reuse existing memory)
    fill!(buffers.f_padded, zero(Complex{T}))
    fill!(buffers.g_padded, zero(Complex{T}))
    
    # Fill with reversed bin counts and wake values
    @inbounds for i in 1:nbins
        buffers.f_padded[i] = complex(buffers.bin_counts[nbins - i + 1], zero(T))
        buffers.g_padded[i] = complex(buffers.wake_values[i], zero(T))
    end
    
    # In-place FFT operations 
    fft_inplace!(buffers.f_padded, buffers.bitrev_workspace)
    fft_inplace!(buffers.g_padded, buffers.bitrev_workspace)
    
    # Element-wise multiplication into fft_result workspace
    @inbounds for i in 1:pad_n
        buffers.fft_result[i] = buffers.f_padded[i] * buffers.g_padded[i]
    end
    
    # In-place IFFT
    ifft_inplace!(buffers.fft_result, buffers.bitrev_workspace)
    
    # 4. Extract and Apply
    @inbounds for i in 1:nbins
        buffers.convol_result[i] = real(buffers.fft_result[nbins - i + 1])
    end
    
    scale = bunch_charge 
    @inbounds for i in eachindex(z)
        idx = clamp(floor(Int, (z[i] - z_min) * inv_bw) + 1, 1, nbins)
        ΔE[i] -= buffers.convol_result[idx] * scale
    end
end

# =============================================================================
# 4. HELPER FUNCTIONS FOR ENZYME
# =============================================================================

function compute_std_enzyme(x::Vector{T}) where T<:AbstractFloat
    n = length(x)
    s = zero(T)
    @inbounds for i in 1:n
        s += x[i]
    end
    μ = s / T(n)
    
    var = zero(T)
    @inbounds for i in 1:n
        diff = x[i] - μ
        var += diff * diff
    end
    return sqrt(var / T(n - 1))
end

function compute_mean_enzyme(x::Vector{T}) where T<:AbstractFloat
    n = length(x)
    s = zero(T)
    @inbounds for i in 1:n
        s += x[i]
    end
    return s / T(n)
end

# =============================================================================
# 4b. PHASE ADVANCE FUNCTION 
# =============================================================================

function phase_advance!(z::Vector{T}, ΔE::Vector{T}, η::T, harmonic::Int,
                        β::T, E0::T, rf_factor::T, ϕs::T, mass::T, α_c::T,
                        update_η::Bool) where T<:AbstractFloat
    γ0 = E0 / mass
    
    if update_η
        # Per-particle η calculation based on individual energy deviations
        @inbounds for i in eachindex(z)
            Δγ_i = ΔE[i] / mass
            η_i = α_c - T(1)/(γ0 + Δγ_i)^2
            
            coeff_i = T(2π) * T(harmonic) * η_i / (β * β * E0)
            ϕ_i = -(z[i] * rf_factor - ϕs)
            ϕ_i += coeff_i * ΔE[i]
            z[i] = (-ϕ_i + ϕs) / rf_factor
        end
    else
        # Use global η for all particles
        coeff = T(2π) * T(harmonic) * η / (β * β * E0)
        @inbounds for i in eachindex(z)
            ϕ_i = -(z[i] * rf_factor - ϕs)
            ϕ_i += coeff * ΔE[i]
            z[i] = (-ϕ_i + ϕs) / rf_factor
        end
    end
    return nothing
end

# =============================================================================
# 5. EVOLUTION ENGINE (Instrumented version for plotting)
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
    bunch_charge = T(1.72e11) * T(1.60217663e-19)

    for turn in 1:cfg.n_turns
        σ_z = std(z)
        history.sigma_z[turn] = σ_z
        history.sigma_E[turn] = std(ΔE)
        history.E0_history[turn] = E0_curr
        
        # RF kick
        for i in eachindex(z)
            ϕ_val = -z[i] * rf_factor + T(cfg.ϕs_base)
            ΔE[i] += T(cfg.voltage_base) * (sin(ϕ_val) - sin_ϕs)
        end
        
        # Quantum excitation (before SR damping, using current E0)
        if cfg.use_excitation
            ∂U_∂E = T(4) * T(8.85e-5) * (E0_curr/T(1e9))^3 / T(cfg.radius_base)
            excitation = sqrt(max(T(0), T(1) - (T(1) - ∂U_∂E)^2)) * T(cfg.σ_E0)
            
            offset = (turn - 1) * n_particles
            for i in eachindex(ΔE)
                ΔE[i] += excitation * buffers.random_buffer[offset + i]
            end
        end
        
        # SR damping
        if cfg.SR_damping
            ∂U_∂E = T(4) * T(8.85e-5) * (E0_curr/T(1e9))^3 / T(cfg.radius_base)
            damping_factor = T(1) - ∂U_∂E
            
            for i in eachindex(ΔE)
                ΔE[i] *= damping_factor
            end
        end
        
        # Wakefield
        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                           T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
            
            # Update E0 based on mean energy deviation after wakefield
            # if cfg.update_E0
            #     mean_ΔE = mean(ΔE)
            #     E0_curr = E0_curr + mean_ΔE
            #     for i in 1:n_particles
            #         ΔE[i] -= mean_ΔE
            #     end
            # end
            
            if turn == cfg.n_turns
                history.last_bin_centers .= buffers.bin_centers
                history.last_wake_func .= buffers.wake_values
                history.last_wake_potential .= buffers.convol_result
            end
        end
        
        # Update beam parameters if E0 is being tracked
        # if cfg.update_E0
        #     γ0 = E0_curr / T(cfg.mass)
        #     β0 = sqrt(T(1) - T(1)/γ0^2)
        #     η0 = T(cfg.α_c_base) - T(1)/γ0^2
            
        #     # Additional SR energy loss to reference energy
        #     if cfg.SR_damping
        #         energy_loss = T(4) * T(8.85e-5) * (E0_curr/T(1e9))^3 / T(cfg.radius_base) * E0_curr / T(4)
        #         E0_curr = E0_curr - energy_loss
        #         γ0 = E0_curr / T(cfg.mass)
        #         β0 = sqrt(T(1) - T(1)/γ0^2)
        #     end
        # end
        
        # Phase advance (with optional per-particle η)
        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor, 
                      T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)
        
        # Update rf_factor for next turn (tracks β0 changes)
        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end
end

# =============================================================================
# 6. CORE EVOLUTION FUNCTION (For Enzyme AD - returns scalar)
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
    bunch_charge = T(1.72e11) * T(1.60217663e-19)

    for turn in 1:cfg.n_turns
        σ_z = compute_std_enzyme(z)
        
        # RF kick
        @inbounds for i in eachindex(z)
            ϕ_val = -z[i] * rf_factor + T(cfg.ϕs_base)
            ΔE[i] += T(cfg.voltage_base) * (sin(ϕ_val) - sin_ϕs)
        end
        
        # Quantum excitation (before SR damping)
        if cfg.use_excitation
            ∂U_∂E = T(4) * T(8.85e-5) * (E0_curr/T(1e9))^3 / T(cfg.radius_base)
            excitation = sqrt(max(T(0), T(1) - (T(1) - ∂U_∂E)^2)) * T(cfg.σ_E0)
            
            offset = (turn - 1) * n_particles
            @inbounds for i in eachindex(ΔE)
                ΔE[i] += excitation * buffers.random_buffer[offset + i]
            end
        end
        
        # SR damping
        if cfg.SR_damping
            ∂U_∂E = T(4) * T(8.85e-5) * (E0_curr/T(1e9))^3 / T(cfg.radius_base)
            damping_factor = T(1) - ∂U_∂E
            
            @inbounds for i in eachindex(ΔE)
                ΔE[i] *= damping_factor
            end
        end
        
        # Wakefield
        if cfg.use_wakefield
            apply_wakefield!(z, ΔE, buffers, T(cfg.Rs), T(cfg.Qr), T(cfg.freq_res),
                           T(cfg.freq_rf_base), bunch_charge, σ_z, E0_curr)
            
            # Update E0 based on mean energy deviation after wakefield
            # if cfg.update_E0
            #     mean_ΔE = compute_mean_enzyme(ΔE)
            #     E0_curr = E0_curr + mean_ΔE
            #     @inbounds for i in 1:n_particles
            #         ΔE[i] -= mean_ΔE
            #     end
            # end
        end
        
        # # Update beam parameters if E0 is being tracked
        # if cfg.update_E0
        #     γ0 = E0_curr / T(cfg.mass)
        #     β0 = sqrt(T(1) - T(1)/γ0^2)
        #     η0 = T(cfg.α_c_base) - T(1)/γ0^2
            
        #     # Additional SR energy loss to reference energy
        #     if cfg.SR_damping
        #         energy_loss = T(4) * T(8.85e-5) * (E0_curr/T(1e9))^3 / T(cfg.radius_base) * E0_curr / T(4)
        #         E0_curr = E0_curr - energy_loss
        #         γ0 = E0_curr / T(cfg.mass)
        #         β0 = sqrt(T(1) - T(1)/γ0^2)
        #     end
        # end
        
        # Phase advance (with optional per-particle η)
        phase_advance!(z, ΔE, η0, cfg.harmonic, β0, E0_curr, rf_factor, 
                    T(cfg.ϕs_base), T(cfg.mass), T(cfg.α_c_base), cfg.update_η)
        
        # Update rf_factor for next turn (tracks β0 changes)
        rf_factor = T(cfg.freq_rf_base) * T(2π) / (β0 * T(SPEED_LIGHT))
    end
    
    return compute_std_enzyme(ΔE) / T(1e6)  # Return σ_E in MeV
end

# =============================================================================
# 7. ENZYME WRAPPER FUNCTIONS 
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
    
    # Create a modified config with the new voltage
    cfg_mod = SimulationConfig(
        cfg.E0_base, cfg.mass, voltage, cfg.harmonic,
        cfg.radius_base, cfg.pipe_radius, cfg.α_c_base, cfg.ϕs_base,
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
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
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
    )
    
    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

function run_enzyme_multiparam_wrapper(param_vec::Vector{Float64}, 
                                        z_init::Vector{Float64}, 
                                        ΔE_init::Vector{Float64}, 
                                        cfg::SimulationConfig,
                                        buffers::EnzymeBuffers{Float64})
    
    voltage = param_vec[1]
    E0_val  = length(param_vec) >= 2 ? param_vec[2] : cfg.E0_base
    phis_val = length(param_vec) >= 3 ? param_vec[3] : cfg.ϕs_base
    alph_val = length(param_vec) >= 4 ? param_vec[4] : cfg.α_c_base
    rad_val  = length(param_vec) >= 5 ? param_vec[5] : cfg.radius_base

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
        cfg.freq_rf_base, cfg.n_turns, cfg.use_wakefield, cfg.update_η,
        cfg.update_E0, cfg.SR_damping, cfg.use_excitation, cfg.σ_E0,
        cfg.n_particles, cfg.nbins, cfg.Rs, cfg.Qr, cfg.freq_res
    )

    return longitudinal_evolve_enzyme!(z, ΔE, cfg_mod, buffers)
end

# =============================================================================
# 8. DERIVATIVE COMPUTATION FUNCTIONS
# =============================================================================

function compute_enzyme_derivative(param_type::Symbol, param_value::Float64, cfg::SimulationConfig,
                                z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64})
    if param_type == :voltage
        result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, run_enzyme_forward_voltage,
                                Enzyme.Duplicated(param_value, 1.0),
                                Enzyme.Const(cfg), Enzyme.Const(z_init),
                                Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
                                Enzyme.Const(buffers))
        return result[2], result[1] 
    elseif param_type == :energy
        result = Enzyme.autodiff(Enzyme.ForwardWithPrimal, run_enzyme_forward_energy,
                                Enzyme.Duplicated(param_value, 1.0),
                                Enzyme.Const(cfg), Enzyme.Const(z_init),
                                Enzyme.Const(ΔE_init), Enzyme.Const(random_vals),
                                Enzyme.Const(buffers))
        return result[2], result[1]
    else
        error("Unknown param_type: $param_type. Use :voltage or :energy")
    end
end

function finite_diff_derivative(param_type::Symbol, param_value::Float64, cfg::SimulationConfig,
                                z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                                random_vals::Vector{Float64}, buffers::EnzymeBuffers{Float64}; rel_ε::Float64=1e-5)
    run_fn = param_type == :voltage ? run_enzyme_forward_voltage : run_enzyme_forward_energy
    ε = abs(param_value) * rel_ε
    f_plus = run_fn(param_value + ε, cfg, z_init, ΔE_init, random_vals, buffers)
    f_minus = run_fn(param_value - ε, cfg, z_init, ΔE_init, random_vals, buffers)
    return (f_plus - f_minus) / (2ε)
end

# =============================================================================
# 9. HELPER FUNCTIONS
# =============================================================================

function ensure_plot_dir()
    isdir(PLOT_DIR) || mkpath(PLOT_DIR)
end

function setup_params()
    Volt = 24e6; energy = 10e9; freq = 591e6; harm = 7560
    alphac = 1.0/31/31
    sige_rel = 5.5e-4
    σ_E0 = sige_rel * energy
    Rs = 5e3; Qr = 1.0; freq_res = 20e9
    
    tunes_s = sqrt(Volt * harm * alphac / (2*π*energy))
    sigphi = sige_rel * harm * alphac / tunes_s
    σ_z0 = sigphi / (2*π*freq) * SPEED_LIGHT
    
    return (E0=energy, mass=MASS_ELECTRON, voltage=Volt, harmonic=harm, 
            radius=250.0, pipe_radius=0.00025, α_c=alphac, ϕs=5π/6, 
            freq_rf=freq, σ_E0=σ_E0, Rs=Rs, Qr=Qr, freq_res=freq_res, σ_z0=σ_z0)
end

function generate_initial_conditions(n_particles::Int, n_turns::Int, σ_z::Float64, σ_E::Float64, seed::Int)
    Random.seed!(seed)
    
    initial_sample_size = min(10000, n_particles)
    z_samples = randn(initial_sample_size) .* σ_z
    E_samples = randn(initial_sample_size) .* σ_E
    
    Σ = [cov(z_samples, z_samples) cov(z_samples, E_samples);
        cov(z_samples, E_samples) cov(E_samples, E_samples)]
    Σ = Symmetric(Σ)
    
    dist = MvNormal([0.0, 0.0], Σ)
    samples = rand(dist, n_particles)
    
    z_init = samples[1, :]
    ΔE_init = samples[2, :]
    
    Random.seed!(seed + 5000)
    random_vals = randn(n_particles * n_turns)
    
    return z_init, ΔE_init, random_vals
end

# =============================================================================
# 10. SANITY CHECK 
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
# 11. STEP SIZE TUNING STUDY 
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
# 12. TIMING STUDY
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
# 13. SCALING STUDY 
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
    
    # Fit scaling line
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
    
    # Fit scaling line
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
    
    # Memory vs Particles
    ax1 = Axis(fig[1, 1], title="Memory Usage vs Particles", 
            xlabel="Particles", ylabel="Memory (MB)", xscale=log10, yscale=log10)
    enzyme_mem_p = get_data(scaling_particles, :enzyme_mem) ./ 1024^2
    scatterlines!(ax1, p_counts, enzyme_mem_p, 
                label="Enzyme", color=:steelblue, linewidth=3, markersize=12)

    # Allocations vs Particles
    ax2 = Axis(fig[1, 2], title="Allocations vs Particles", 
            xlabel="Particles", ylabel="Allocations (Count)", xscale=log10, yscale=log10)
    enzyme_allocs_p = get_data(scaling_particles, :enzyme_allocs)
    scatterlines!(ax2, p_counts, enzyme_allocs_p, 
                label="Enzyme", color=:steelblue, linewidth=3, markersize=12)

    # Memory vs Turns 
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

    # Allocations vs Turns
    ax4 = Axis(fig[2, 2], title="Allocations vs Turns", 
            xlabel="Turns", ylabel="Allocations (Count)", xscale=log10, yscale=log10)
    enzyme_allocs_t = get_data(scaling_turns, :enzyme_allocs)
    scatterlines!(ax4, t_counts, enzyme_allocs_t, 
                label="Enzyme", color=:darkgreen, linewidth=3, markersize=12)
    
    # Show allocation scaling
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
# 14. CONVERGENCE STUDY 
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

# =============================================================================
# 15. MULTI-PARAMETER SCALING BENCHMARK 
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
                    Duplicated(_p, _dp), 
                    Const(z_init), Const(ΔE_init), Const(cfg), Const(buffers))

    for k in param_counts
        p_vec = base_params[1:k]
        dp_vec = zero(p_vec)
        
        ts_enz = Float64[]
        for _ in 1:n_trials
            fill!(dp_vec, 0.0)
            t = @elapsed Enzyme.autodiff(Enzyme.Reverse, run_enzyme_multiparam_wrapper, 
                                        Duplicated(p_vec, dp_vec), 
                                        Const(z_init), Const(ΔE_init), Const(cfg), Const(buffers))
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
# 16. HAISSINSKI VALIDATION PLOTS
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
        
        # Skip Wake 3x for sigma_E if requested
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
    
    # Use Wake 1x history (index 2)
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
# 17. MAIN FUNCTION
# =============================================================================

function main()
    println("="^80)
    println("HAISSINSKI + ENZYME AD - OPTIMIZED (Zero-allocation FFT)")
    println("="^80)
    println("\nKey Optimizations:")
    println("  ✓ In-place iterative FFT (Enzyme-compatible, pure Julia)")
    println("  ✓ Pre-allocated buffers (zero allocations in hot loop)")
    println("  ✓ Bit-reversal workspace reuse")
    println("  → Memory growth should now be O(1) with turns, not O(n)")
    
    ensure_plot_dir()
    params = setup_params()
    
    println("\nPhysics Parameters:")
    @printf("  E0 = %.2f GeV, Voltage = %.2f MV\n", params.E0/1e9, params.voltage/1e6)
    @printf("  σ_E0 = %.2f MeV, σ_z0 = %.3f mm\n", params.σ_E0/1e6, params.σ_z0*1e3)
    
    # Simulation settings
    n_particles = 100000
    n_turns = 5000
    nbins =  256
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
    
    # ==========================================================================
    # PART A: HAISSINSKI VALIDATION PLOTS
    # ==========================================================================
    println("\n" * "="^80)
    println("PART A: HAISSINSKI VALIDATION")
    println("="^80)
    
    histories, final_zs, labels, nbins_val = run_haissinski_validation(params, n_particles, 10000, nbins)
    
    plot_bunch_lengthening(final_zs, labels, params, "bunch_lengthening.png")
    plot_parameter_evolution(histories, labels, "parameter_evolution.png"; exclude_3x_sigma_E=true)
    plot_wake_diagnostics(histories, nbins_val, "wake_diagnostics.png")
    
    # ==========================================================================
    # PART B: SANITY CHECK 
    # ==========================================================================
    # println("\n" * "="^80)
    # println("PART B: SANITY CHECK - Phase Space Evolution")
    # println("="^80)
    # plot_sanity_check(cfg, params, "sanity_check.png")
    
    # # ==========================================================================
    # # PART C: STEP SIZE TUNING STUDY 
    # # ==========================================================================
    # println("\n" * "="^80)
    # println("PART C: STEP SIZE TUNING STUDY")
    # println("="^80)
    
    # step_results_voltage = run_step_size_study(:voltage, cfg, params, 42)
    # step_results_energy = run_step_size_study(:energy, cfg, params, 42)
    # plot_step_size_study(step_results_voltage, step_results_energy, "step_size_study.png")
    
    # println("\n  Voltage - optimal step sizes (lowest error):")
    # min_idx_v = argmin(step_results_voltage.errors)
    # @printf("    Best rel_ε = %.0e, error = %.2e\n", 
    #         step_results_voltage.rel_epsilons[min_idx_v], step_results_voltage.errors[min_idx_v])
    
    # println("\n  Energy - optimal step sizes (lowest error):")
    # min_idx_e = argmin(step_results_energy.errors)
    # @printf("    Best rel_ε = %.0e, error = %.2e\n", 
    #         step_results_energy.rel_epsilons[min_idx_e], step_results_energy.errors[min_idx_e])
    
    # # ==========================================================================
    # # PART D: TIMING STUDY 
    # # ==========================================================================
    # println("\n" * "="^80)
    # println("PART D: TIMING STUDY")
    # println("="^80)
    
    # timing_voltage = run_timing_study(:voltage, cfg, params)
    # timing_energy = run_timing_study(:energy, cfg, params)
    # plot_timing_study(timing_voltage, timing_energy, "timing_study.png")
    
    # println("\n  Voltage timing:")
    # @printf("    Forward: %.3f ± %.3f s\n", timing_voltage.forward_mean, timing_voltage.forward_std)
    # @printf("    Enzyme:  %.3f ± %.3f s\n", timing_voltage.enzyme_mean, timing_voltage.enzyme_std)
    # @printf("    FD:      %.3f ± %.3f s\n", timing_voltage.fd_mean, timing_voltage.fd_std)
    # @printf("    Speedup: %.2fx\n", timing_voltage.fd_mean / timing_voltage.enzyme_mean)
    
    # println("\n  Energy timing:")
    # @printf("    Forward: %.3f ± %.3f s\n", timing_energy.forward_mean, timing_energy.forward_std)
    # @printf("    Enzyme:  %.3f ± %.3f s\n", timing_energy.enzyme_mean, timing_energy.enzyme_std)
    # @printf("    FD:      %.3f ± %.3f s\n", timing_energy.fd_mean, timing_energy.fd_std)
    # @printf("    Speedup: %.2fx\n", timing_energy.fd_mean / timing_energy.enzyme_mean)
    
    # ==========================================================================
    # PART E: SCALING STUDY (ENZYME ONLY - Testing Memory Optimization)
    # ==========================================================================
    println("\n" * "="^80)
    println("PART E: SCALING STUDY - ENZYME ONLY")
    println("="^80)
    
    cfg_scaling = SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
        n_turns, use_wakefield, true, true, true, true, params.σ_E0, n_particles, nbins,
        params.Rs, params.Qr, params.freq_res
    )
    
    particle_counts = [10000, 50000, 75000, 100000]
    turn_counts = [500, 1000, 2000, 5000]
    
    # println("\n--- VOLTAGE ---")
    # scaling_particles_v = run_scaling_study_particles(:voltage, particle_counts, cfg_scaling, params)
    # scaling_turns_v = run_scaling_study_turns(:voltage, turn_counts, cfg_scaling, params)
    # plot_scaling_study(scaling_particles_v, scaling_turns_v, :voltage, "scaling_study_voltage.png")
    # plot_scaling_resources(scaling_particles_v, scaling_turns_v, :voltage, "resource_scaling_voltage.png")

    println("\n--- ENERGY ---")
    scaling_particles_e = run_scaling_study_particles(:energy, particle_counts, cfg_scaling, params)
    scaling_turns_e = run_scaling_study_turns(:energy, turn_counts, cfg_scaling, params)
    plot_scaling_study(scaling_particles_e, scaling_turns_e, :energy, "scaling_study_energy.png")
    plot_scaling_resources(scaling_particles_e, scaling_turns_e, :energy, "resource_scaling_energy.png")
    
    # ==========================================================================
    # PART F: CONVERGENCE STUDY (COMMENTED OUT - uncomment if needed)
    # ==========================================================================
    # println("\n" * "="^80)
    # println("PART F: CONVERGENCE STUDY - VOLTAGE")
    # println("="^80)
    
    # results_voltage = run_convergence_study(:voltage, sample_counts, cfg, params)
    # plot_convergence(results_voltage, :voltage, "convergence_voltage.png")
    # plot_enzyme_vs_fd(results_voltage, :voltage, "enzyme_vs_fd_voltage.png")
    # print_final_statistics(results_voltage, :voltage)
    
    # println("\n" * "="^80)
    # println("PART G: CONVERGENCE STUDY - ENERGY")
    # println("="^80)
    
    # results_energy = run_convergence_study(:energy, sample_counts, cfg, params)
    # plot_convergence(results_energy, :energy, "convergence_energy.png")
    # plot_enzyme_vs_fd(results_energy, :energy, "enzyme_vs_fd_energy.png")
    # print_final_statistics(results_energy, :energy)
    
    # ==========================================================================
    # PART H: MULTI-PARAMETER STUDY (COMMENTED OUT - uncomment if needed)
    # ==========================================================================
    # println("\n" * "="^80)
    # println("PART H: MULTI-PARAMETER SCALING")
    # println("="^80)
    
    # p_counts, t_enz, t_fd = run_multiparameter_benchmark(cfg, params, 3)
    # plot_multiparam_scaling(p_counts, t_enz, t_fd, "multiparam_scaling.png")
    
    # ==========================================================================
    # SUMMARY
    # ==========================================================================
    println("\n" * "="^80)
    println("SCALING STUDY COMPLETE!")
    println("="^80)
    
    return nothing
end

main()