"""
    Quantum excitation (stochastic energy kicks).
"""

"""
    apply_quantum_excitation!(ΔE, buffers, E0_curr, radius, σ_E0, turn, n_particles)

Apply quantum excitation kicks using pre-generated random numbers from the buffer.
"""
function apply_quantum_excitation!(ΔE::Vector{T}, buffers::EnzymeBuffers{T},
                                   E0_curr::T, radius::T, σ_E0::T,
                                   turn::Int, n_particles::Int) where T<:AbstractFloat
    ∂U_∂E = compute_dU_dE(E0_curr, radius)
    excitation = sqrt(max(T(0), T(1) - (T(1) - ∂U_∂E)^2)) * σ_E0

    offset = (turn - 1) * n_particles
    @inbounds for i in eachindex(ΔE)
        ΔE[i] += excitation * buffers.random_buffer[offset + i]
    end
    return nothing
end