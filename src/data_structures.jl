# """
#     Data structures for simulation configuration, buffers, and history tracking.
# """

# # =============================================================================
# # Enzyme-compatible pre-allocated buffers (zero-allocation hot loop)
# # =============================================================================

# struct EnzymeBuffers{T<:AbstractFloat}
#     random_buffer::Vector{T}
#     bin_centers::Vector{T}
#     bin_counts::Vector{T}
#     wake_values::Vector{T}
#     convol_result::Vector{T}
#     # Pre-allocated FFT buffers (eliminates all allocations in hot loop)
#     f_padded::Vector{Complex{T}}
#     g_padded::Vector{Complex{T}}
#     fft_result::Vector{Complex{T}}
#     bitrev_workspace::Vector{Int}
#     n_particles::Int
# end

# function create_enzyme_buffers(n_particles::Int, n_turns::Int, nbins::Int, ::Type{T}=Float64) where T
#     pad_n = 2 * nbins
#     EnzymeBuffers{T}(
#         Vector{T}(undef, n_particles * n_turns),
#         Vector{T}(undef, nbins),
#         Vector{T}(undef, nbins),
#         Vector{T}(undef, nbins),
#         Vector{T}(undef, nbins),
#         Vector{Complex{T}}(undef, pad_n),     # f_padded
#         Vector{Complex{T}}(undef, pad_n),     # g_padded
#         Vector{Complex{T}}(undef, pad_n),     # fft_result
#         Vector{Int}(undef, pad_n),            # bitrev_workspace
#         n_particles
#     )
# end

# # =============================================================================
# # Shadow buffers for Enzyme forward-mode AD
# # =============================================================================

# """
#     zero_shadow!(buf::EnzymeBuffers{Float64})

# Zero all fields of an EnzymeBuffers struct. Call before each Enzyme.autodiff
# invocation to reset accumulated tangent values in the shadow.
# """
# function zero_shadow!(buf::EnzymeBuffers{Float64})
#     fill!(buf.random_buffer, 0.0)
#     fill!(buf.bin_centers, 0.0)
#     fill!(buf.bin_counts, 0.0)
#     fill!(buf.wake_values, 0.0)
#     fill!(buf.convol_result, 0.0)
#     fill!(buf.f_padded, complex(0.0, 0.0))
#     fill!(buf.g_padded, complex(0.0, 0.0))
#     fill!(buf.fft_result, complex(0.0, 0.0))
#     fill!(buf.bitrev_workspace, 0)
# end

# """
#     create_shadow_buffers(n_particles, n_turns, nbins)

# Create zero-initialized shadow buffers for Enzyme forward-mode AD.
# Use as the second argument in `Enzyme.Duplicated(buffers, shadow)`.

# Can be pre-allocated once and reused across multiple AD calls — just call
# `zero_shadow!(shadow)` before each call (done automatically by the
# `compute_enzyme_derivative` and `compute_distribution_derivative` functions).
# """
# function create_shadow_buffers(n_particles::Int, n_turns::Int, nbins::Int)
#     buf = create_enzyme_buffers(n_particles, n_turns, nbins)
#     zero_shadow!(buf)
#     return buf
# end

# # =============================================================================
# # Simulation configuration (immutable)
# # =============================================================================

# struct SimulationConfig
#     E0_base::Float64
#     mass::Float64
#     voltage_base::Float64
#     harmonic::Int
#     radius_base::Float64
#     pipe_radius::Float64
#     α_c_base::Float64
#     ϕs_base::Float64
#     freq_rf_base::Float64
#     n_turns::Int
#     use_wakefield::Bool
#     update_η::Bool
#     update_E0::Bool
#     SR_damping::Bool
#     use_excitation::Bool
#     σ_E0::Float64
#     n_particles::Int
#     nbins::Int
#     Rs::Float64
#     Qr::Float64
#     freq_res::Float64
# end

# # =============================================================================
# # Simulation history (mutable, for instrumented runs)
# # =============================================================================

# mutable struct SimHistory
#     turn_idx::Vector{Int}
#     sigma_z::Vector{Float64}
#     sigma_E::Vector{Float64}
#     E0_history::Vector{Float64}
#     last_bin_centers::Vector{Float64}
#     last_wake_func::Vector{Float64}
#     last_wake_potential::Vector{Float64}
# end

# function create_history(n_turns::Int, nbins::Int)
#     SimHistory(collect(1:n_turns), zeros(n_turns), zeros(n_turns), zeros(n_turns),
#                zeros(nbins), zeros(nbins), zeros(nbins))
# end

"""
    Data structures for simulation configuration, buffers, and history tracking.
"""

# =============================================================================
# Enzyme-compatible pre-allocated buffers (zero-allocation hot loop)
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

# =============================================================================
# Shadow buffers for Enzyme forward-mode AD
# =============================================================================

"""
    zero_shadow!(buf::EnzymeBuffers{Float64})

Zero all fields of an EnzymeBuffers struct. Call before each Enzyme.autodiff
invocation to reset accumulated tangent values in the shadow.
"""
function zero_shadow!(buf::EnzymeBuffers{Float64})
    fill!(buf.random_buffer, 0.0)
    fill!(buf.bin_centers, 0.0)
    fill!(buf.bin_counts, 0.0)
    fill!(buf.wake_values, 0.0)
    fill!(buf.convol_result, 0.0)
    fill!(buf.f_padded, complex(0.0, 0.0))
    fill!(buf.g_padded, complex(0.0, 0.0))
    fill!(buf.fft_result, complex(0.0, 0.0))
    fill!(buf.bitrev_workspace, 0)
end

"""
    create_shadow_buffers(n_particles, n_turns, nbins)

Create zero-initialized shadow buffers for Enzyme forward-mode AD.
Use as the second argument in `Enzyme.Duplicated(buffers, shadow)`.

Can be pre-allocated once and reused across multiple AD calls — just call
`zero_shadow!(shadow)` before each call (done automatically by the
`compute_enzyme_derivative` and `compute_distribution_derivative` functions).
"""
function create_shadow_buffers(n_particles::Int, n_turns::Int, nbins::Int)
    buf = create_enzyme_buffers(n_particles, n_turns, nbins)
    zero_shadow!(buf)
    return buf
end

# =============================================================================
# Simulation configuration (immutable)
# =============================================================================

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
    n_bunch::Float64          # Number of real bunch particles (was hardcoded 1.72e11)
end

"""
    SimulationConfig(E0, mass, voltage, harmonic, radius, pipe_radius, α_c, ϕs,
                     freq_rf, n_turns, use_wf, update_η, update_E0, SR, excite,
                     σ_E0, n_particles, nbins, Rs, Qr, freq_res)

Backward-compatible constructor: defaults n_bunch to 1.72e11 when not provided.
"""
function SimulationConfig(E0_base, mass, voltage_base, harmonic,
                          radius_base, pipe_radius, α_c_base, ϕs_base,
                          freq_rf_base, n_turns, use_wakefield, update_η,
                          update_E0, SR_damping, use_excitation, σ_E0,
                          n_particles, nbins, Rs, Qr, freq_res)
    SimulationConfig(E0_base, mass, voltage_base, harmonic,
                     radius_base, pipe_radius, α_c_base, ϕs_base,
                     freq_rf_base, n_turns, use_wakefield, update_η,
                     update_E0, SR_damping, use_excitation, σ_E0,
                     n_particles, nbins, Rs, Qr, freq_res,
                     1.72e11)   # default n_bunch for backward compat
end

# =============================================================================
# Simulation history (mutable, for instrumented runs)
# =============================================================================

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