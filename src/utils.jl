# """
#     Utility functions: in-place FFT, Enzyme-compatible statistics, initial conditions, etc.
# """

# # =============================================================================
# # IN-PLACE ITERATIVE FFT (Enzyme-compatible, allocation-free)
# # =============================================================================

# """
# Bit-reversal permutation for FFT
# """
# function bitreverse_permute!(x::Vector{Complex{T}}, workspace::Vector{Int}) where T
#     n = length(x)
#     bits = trailing_zeros(n)

#     @inbounds for i in 0:(n-1)
#         j = 0
#         for k in 0:(bits-1)
#             j |= ((i >> k) & 1) << (bits - 1 - k)
#         end
#         workspace[i+1] = j + 1
#     end

#     @inbounds for i in 1:n
#         j = workspace[i]
#         if i < j
#             x[i], x[j] = x[j], x[i]
#         end
#     end
# end

# """
# In-place Cooley-Tukey FFT (iterative, no allocations)
# Enzyme can differentiate through this because it's pure Julia
# """
# function fft_inplace!(x::Vector{Complex{T}}, bitrev_workspace::Vector{Int}) where T
#     n = length(x)

#     # Bit-reversal permutation
#     bitreverse_permute!(x, bitrev_workspace)

#     # Cooley-Tukey FFT
#     len = 2
#     while len <= n
#         halflen = len ÷ 2
#         angle = -T(2π) / T(len)

#         @inbounds for i in 1:len:n
#             w = complex(T(1), T(0))
#             wn = complex(cos(angle), sin(angle))

#             for j in 0:(halflen-1)
#                 idx_even = i + j
#                 idx_odd = i + j + halflen

#                 t = w * x[idx_odd]
#                 u = x[idx_even]

#                 x[idx_even] = u + t
#                 x[idx_odd] = u - t

#                 w *= wn
#             end
#         end

#         len *= 2
#     end

#     return x
# end

# """
# In-place inverse FFT
# """
# function ifft_inplace!(x::Vector{Complex{T}}, bitrev_workspace::Vector{Int}) where T
#     n = length(x)

#     # Conjugate
#     @inbounds for i in 1:n
#         x[i] = conj(x[i])
#     end

#     # Forward FFT
#     fft_inplace!(x, bitrev_workspace)

#     # Conjugate and scale
#     inv_n = T(1) / T(n)
#     @inbounds for i in 1:n
#         x[i] = conj(x[i]) * inv_n
#     end

#     return x
# end

# # =============================================================================
# # ENZYME-COMPATIBLE STATISTICS (no allocations)
# # =============================================================================

# function compute_std_enzyme(x::Vector{T}) where T<:AbstractFloat
#     n = length(x)
#     s = zero(T)
#     @inbounds for i in 1:n
#         s += x[i]
#     end
#     μ = s / T(n)

#     var = zero(T)
#     @inbounds for i in 1:n
#         diff = x[i] - μ
#         var += diff * diff
#     end
#     return sqrt(var / T(n - 1))
# end

# function compute_mean_enzyme(x::Vector{T}) where T<:AbstractFloat
#     n = length(x)
#     s = zero(T)
#     @inbounds for i in 1:n
#         s += x[i]
#     end
#     return s / T(n)
# end

# function compute_skewness_enzyme(x::Vector{T}) where T<:AbstractFloat
#     n = length(x)
#     s = zero(T)
#     @inbounds for i in 1:n
#         s += x[i]
#     end
#     μ = s / T(n)

#     m2 = zero(T)
#     m3 = zero(T)
#     @inbounds for i in 1:n
#         diff = x[i] - μ
#         diff2 = diff * diff
#         m2 += diff2
#         m3 += diff2 * diff
#     end
#     m2 /= T(n)
#     m3 /= T(n)
    
#     σ = sqrt(m2)
#     if σ < T(1e-10)
#         return zero(T)
#     end
    
#     return m3 / (σ^3)
# end

# function compute_kurtosis_enzyme(x::Vector{T}) where T<:AbstractFloat
#     n = length(x)
#     s = zero(T)
#     @inbounds for i in 1:n
#         s += x[i]
#     end
#     μ = s / T(n)

#     m2 = zero(T)
#     m4 = zero(T)
#     @inbounds for i in 1:n
#         diff = x[i] - μ
#         diff2 = diff * diff
#         m2 += diff2
#         m4 += diff2 * diff2
#     end
#     m2 /= T(n)
#     m4 /= T(n)
    
#     σ2 = m2
#     if σ2 < T(1e-10)
#         return T(3.0)  # Normal distribution kurtosis
#     end
    
#     return m4 / (σ2^2)
# end

# # =============================================================================
# # PLOT DIRECTORY & PARAMETER SETUP
# # =============================================================================

# function ensure_plot_dir()
#     isdir(PLOT_DIR) || mkpath(PLOT_DIR)
# end

# function setup_params()
#     Volt = 24e6; energy = 10e9; freq = 591e6; harm = 7560
#     alphac = 1.0/31/31
#     sige_rel = 5.5e-4
#     σ_E0 = sige_rel * energy
#     Rs = 5e3; Qr = 1.0; freq_res = 20e9

#     tunes_s = sqrt(Volt * harm * alphac / (2*π*energy))
#     sigphi = sige_rel * harm * alphac / tunes_s
#     σ_z0 = sigphi / (2*π*freq) * SPEED_LIGHT

#     return (E0=energy, mass=MASS_ELECTRON, voltage=Volt, harmonic=harm,
#             radius=250.0, pipe_radius=0.00025, α_c=alphac, ϕs=5π/6,
#             freq_rf=freq, σ_E0=σ_E0, Rs=Rs, Qr=Qr, freq_res=freq_res, σ_z0=σ_z0)
# end

# function generate_initial_conditions(n_particles::Int, n_turns::Int, σ_z::Float64, σ_E::Float64, seed::Int)
#     Random.seed!(seed)

#     initial_sample_size = min(10000, n_particles)
#     z_samples = randn(initial_sample_size) .* σ_z
#     E_samples = randn(initial_sample_size) .* σ_E

#     Σ = [cov(z_samples, z_samples) cov(z_samples, E_samples);
#          cov(z_samples, E_samples) cov(E_samples, E_samples)]
#     Σ = Symmetric(Σ)

#     dist = MvNormal([0.0, 0.0], Σ)
#     samples = rand(dist, n_particles)

#     z_init = samples[1, :]
#     ΔE_init = samples[2, :]

#     Random.seed!(seed + 5000)
#     random_vals = randn(n_particles * n_turns)

#     return z_init, ΔE_init, random_vals
# end

"""
    Utility functions: in-place FFT, Enzyme-compatible statistics, initial conditions,
    peak current / RF frequency conversions, etc.
"""

# =============================================================================
# IN-PLACE ITERATIVE FFT (Enzyme-compatible, allocation-free)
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
# ENZYME-COMPATIBLE STATISTICS (no allocations)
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

function compute_skewness_enzyme(x::Vector{T}) where T<:AbstractFloat
    n = length(x)
    s = zero(T)
    @inbounds for i in 1:n
        s += x[i]
    end
    μ = s / T(n)

    m2 = zero(T)
    m3 = zero(T)
    @inbounds for i in 1:n
        diff = x[i] - μ
        diff2 = diff * diff
        m2 += diff2
        m3 += diff2 * diff
    end
    m2 /= T(n)
    m3 /= T(n)
    
    σ = sqrt(m2)
    if σ < T(1e-10)
        return zero(T)
    end
    
    return m3 / (σ^3)
end

function compute_kurtosis_enzyme(x::Vector{T}) where T<:AbstractFloat
    n = length(x)
    s = zero(T)
    @inbounds for i in 1:n
        s += x[i]
    end
    μ = s / T(n)

    m2 = zero(T)
    m4 = zero(T)
    @inbounds for i in 1:n
        diff = x[i] - μ
        diff2 = diff * diff
        m2 += diff2
        m4 += diff2 * diff2
    end
    m2 /= T(n)
    m4 /= T(n)
    
    σ2 = m2
    if σ2 < T(1e-10)
        return T(3.0)  # Normal distribution kurtosis
    end
    
    return m4 / (σ2^2)
end

# =============================================================================
# PEAK CURRENT ↔ BUNCH POPULATION CONVERSIONS
# =============================================================================

"""
    peak_current_to_n_bunch(I_peak, σ_z, β)

Convert peak particle current [particles/s] to number of bunch particles.

    Î = N_bunch * β * c / (√(2π) * σ_z)
    ⟹ N_bunch = Î * √(2π) * σ_z / (β * c)
"""
function peak_current_to_n_bunch(I_peak::Float64, σ_z::Float64, β::Float64=1.0)
    return I_peak * sqrt(2π) * σ_z / (β * SPEED_LIGHT)
end

"""
    n_bunch_to_peak_current(n_bunch, σ_z, β)

Convert number of bunch particles to peak particle current [particles/s].

    Î = N_bunch * β * c / (√(2π) * σ_z)
"""
function n_bunch_to_peak_current(n_bunch::Float64, σ_z::Float64, β::Float64=1.0)
    return n_bunch * β * SPEED_LIGHT / (sqrt(2π) * σ_z)
end

"""
    bunch_charge_from_n_bunch(n_bunch)

Compute total bunch charge [C] from number of particles.
"""
bunch_charge_from_n_bunch(n_bunch::Float64) = n_bunch * E_CHARGE

"""
    compute_β(E0, mass)

Relativistic β = v/c from total energy and rest mass (both in eV).
"""
function compute_β(E0::Float64, mass::Float64)
    γ = E0 / mass
    return sqrt(1.0 - 1.0/γ^2)
end

# =============================================================================
# PLOT DIRECTORY & PARAMETER SETUP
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
    n_bunch = 1.72e11  # number of real bunch particles

    tunes_s = sqrt(Volt * harm * alphac / (2*π*energy))
    sigphi = sige_rel * harm * alphac / tunes_s
    σ_z0 = sigphi / (2*π*freq) * SPEED_LIGHT

    # Compute derived peak current
    β = compute_β(energy, MASS_ELECTRON)
    I_peak = n_bunch_to_peak_current(n_bunch, σ_z0, β)

    return (E0=energy, mass=MASS_ELECTRON, voltage=Volt, harmonic=harm,
            radius=250.0, pipe_radius=0.00025, α_c=alphac, ϕs=5π/6,
            freq_rf=freq, σ_E0=σ_E0, Rs=Rs, Qr=Qr, freq_res=freq_res, σ_z0=σ_z0,
            n_bunch=n_bunch, I_peak=I_peak, β=β)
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