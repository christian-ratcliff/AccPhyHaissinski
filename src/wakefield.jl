# """
#     Resonator wakefield model and application.
# """

# """
#     resonator_wake_at_t(t, Rs, Qr, wr)

# Compute the resonator wake function at time `t`.
# """
# @inline function resonator_wake_at_t(t::T, Rs::T, Qr::T, wr::T) where T<:AbstractFloat
#     if t < zero(T) return zero(T) end
#     Qrp = sqrt(max(Qr^2 - T(0.25), T(1e-9)))
#     wrp = wr * Qrp / Qr
#     return (wr * Rs / Qr) * exp(-wr * t / (T(2) * Qr)) * (cos(wrp * t) - T(0.5) / Qrp * sin(wrp * t))
# end

# """
#     apply_wakefield!(z, ΔE, buffers, Rs, Qr, freq_res, freq_rf, bunch_charge, σ_z, E0)

# Apply collective wakefield kick via FFT-based convolution using pre-allocated buffers.
# """
# function apply_wakefield!(z::Vector{T}, ΔE::Vector{T}, buffers::EnzymeBuffers{T},
#                           Rs::T, Qr::T, freq_res::T, freq_rf::T,
#                           bunch_charge::T, σ_z::T, E0::T) where T<:AbstractFloat

#     nbins = length(buffers.bin_centers)
#     wr = T(2π) * freq_res

#     # 1. Standard Histogram
#     z_min, z_max = -T(10.0) * σ_z, T(10.0) * σ_z
#     bin_width = (z_max - z_min) / T(nbins)
#     inv_bw = T(1) / bin_width

#     fill!(buffers.bin_counts, zero(T))
#     for i in 1:nbins
#         buffers.bin_centers[i] = z_min + (T(i) - T(0.5)) * bin_width
#     end
#     for zi in z
#         idx = floor(Int, (zi - z_min) * inv_bw) + 1
#         if 1 <= idx <= nbins
#             buffers.bin_counts[idx] += T(1) / T(length(z))
#         end
#     end

#     # 2. Construct Wake starting exactly at 0 distance
#     for i in 1:nbins
#         dist = (i - 1) * bin_width
#         t_val = dist / T(SPEED_LIGHT)
#         buffers.wake_values[i] = resonator_wake_at_t(t_val, Rs, Qr, wr)
#     end

#     # 3. LINEAR CONVOLUTION VIA PADDING - USE PRE-ALLOCATED BUFFERS (NO ALLOCATIONS!)
#     pad_n = 2 * nbins

#     # Zero out padding buffers (reuse existing memory)
#     fill!(buffers.f_padded, zero(Complex{T}))
#     fill!(buffers.g_padded, zero(Complex{T}))

#     # Fill with reversed bin counts and wake values
#     @inbounds for i in 1:nbins
#         buffers.f_padded[i] = complex(buffers.bin_counts[nbins - i + 1], zero(T))
#         buffers.g_padded[i] = complex(buffers.wake_values[i], zero(T))
#     end

#     # In-place FFT operations
#     fft_inplace!(buffers.f_padded, buffers.bitrev_workspace)
#     fft_inplace!(buffers.g_padded, buffers.bitrev_workspace)

#     # Element-wise multiplication into fft_result workspace
#     @inbounds for i in 1:pad_n
#         buffers.fft_result[i] = buffers.f_padded[i] * buffers.g_padded[i]
#     end

#     # In-place IFFT
#     ifft_inplace!(buffers.fft_result, buffers.bitrev_workspace)

#     # 4. Extract and Apply
#     @inbounds for i in 1:nbins
#         buffers.convol_result[i] = real(buffers.fft_result[nbins - i + 1])
#     end

#     scale = bunch_charge
#     @inbounds for i in eachindex(z)
#         idx = clamp(floor(Int, (z[i] - z_min) * inv_bw) + 1, 1, nbins)
#         ΔE[i] -= buffers.convol_result[idx] * scale
#     end
# end

#################################
"""
    Resonator wakefield model and application.

    Uses Cloud-in-Cell (CIC) linear interpolation for both scatter (histogram)
    and gather (potential lookup), making the wakefield differentiable w.r.t.
    particle positions z for correct Enzyme AD.
"""

"""
    resonator_wake_at_t(t, Rs, Qr, wr)

Compute the resonator wake function at time `t`.
"""
@inline function resonator_wake_at_t(t::T, Rs::T, Qr::T, wr::T) where T<:AbstractFloat
    if t < zero(T) return zero(T) end
    Qrp = sqrt(max(Qr^2 - T(0.25), T(1e-9)))
    wrp = wr * Qrp / Qr
    return (wr * Rs / Qr) * exp(-wr * t / (T(2) * Qr)) * (cos(wrp * t) - T(0.5) / Qrp * sin(wrp * t))
end

"""
    apply_wakefield!(z, ΔE, buffers, Rs, Qr, freq_res, freq_rf, bunch_charge, σ_z, E0)

Apply collective wakefield kick via FFT-based convolution using pre-allocated buffers.

Uses CIC (Cloud-in-Cell) linear interpolation for scatter and gather so that
the derivative d(ΔE)/d(z) is non-zero, enabling correct Enzyme AD.

Original code used `floor(Int,...)` hard binning:
  - Scatter: bin_counts[idx] += 1/N            → zero derivative w.r.t. z
  - Gather:  ΔE[i] -= convol_result[idx] * s   → piecewise-constant, zero derivative

CIC fix:
  - Scatter: weight split linearly between two nearest bin centers
  - Gather:  wake potential linearly interpolated between two nearest bins
  Both now depend continuously on z → non-zero d(ΔE)/d(z).
"""
function apply_wakefield!(z::Vector{T}, ΔE::Vector{T}, buffers::EnzymeBuffers{T},
                          Rs::T, Qr::T, freq_res::T, freq_rf::T,
                          bunch_charge::T, σ_z::T, E0::T) where T<:AbstractFloat

    nbins = length(buffers.bin_centers)
    wr = T(2π) * freq_res

    # 1. CIC Histogram (differentiable scatter)
    z_min = -T(10.0) * σ_z
    z_max =  T(10.0) * σ_z
    bin_width = (z_max - z_min) / T(nbins)
    inv_bw = T(1) / bin_width
    inv_n  = T(1) / T(length(z))

    fill!(buffers.bin_counts, zero(T))
    @inbounds for i in 1:nbins
        buffers.bin_centers[i] = z_min + (T(i) - T(0.5)) * bin_width
    end

    # CIC scatter: each particle splits its weight linearly between the
    # two nearest bin centers.  frac depends continuously on z[j].
    @inbounds for j in eachindex(z)
        x_cont = (z[j] - z_min) * inv_bw - T(0.5)   # continuous bin-center index
        idx_lo = floor(Int, x_cont) + 1               # 1-based lower bin
        frac   = x_cont - T(idx_lo - 1)               # fraction toward upper bin

        if 1 <= idx_lo <= nbins
            buffers.bin_counts[idx_lo] += (T(1) - frac) * inv_n
        end
        idx_hi = idx_lo + 1
        if 1 <= idx_hi <= nbins
            buffers.bin_counts[idx_hi] += frac * inv_n
        end
    end

    # 2. Construct wake function (unchanged — no z dependence)
    @inbounds for i in 1:nbins
        dist  = T(i - 1) * bin_width
        t_val = dist / T(SPEED_LIGHT)
        buffers.wake_values[i] = resonator_wake_at_t(t_val, Rs, Qr, wr)
    end

    # 3. Linear convolution via zero-padded FFT (unchanged)
    pad_n = 2 * nbins

    fill!(buffers.f_padded, zero(Complex{T}))
    fill!(buffers.g_padded, zero(Complex{T}))

    @inbounds for i in 1:nbins
        buffers.f_padded[i] = complex(buffers.bin_counts[nbins - i + 1], zero(T))
        buffers.g_padded[i] = complex(buffers.wake_values[i], zero(T))
    end

    fft_inplace!(buffers.f_padded, buffers.bitrev_workspace)
    fft_inplace!(buffers.g_padded, buffers.bitrev_workspace)

    @inbounds for i in 1:pad_n
        buffers.fft_result[i] = buffers.f_padded[i] * buffers.g_padded[i]
    end

    ifft_inplace!(buffers.fft_result, buffers.bitrev_workspace)

    @inbounds for i in 1:nbins
        buffers.convol_result[i] = real(buffers.fft_result[nbins - i + 1])
    end

    # 4. CIC Gather (differentiable w.r.t. z)
    scale = bunch_charge
    @inbounds for i in eachindex(z)
        x_cont = (z[i] - z_min) * inv_bw - T(0.5)
        idx_lo = floor(Int, x_cont) + 1
        idx_lo = clamp(idx_lo, 1, nbins)
        idx_hi = clamp(idx_lo + 1, 1, nbins)
        frac   = clamp(x_cont - T(idx_lo - 1), T(0), T(1))

        wake_interp = (T(1) - frac) * buffers.convol_result[idx_lo] +
                             frac   * buffers.convol_result[idx_hi]
        ΔE[i] -= wake_interp * scale
    end
end