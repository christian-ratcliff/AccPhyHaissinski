"""
    Synchrotron radiation damping.
"""

"""
    apply_sr_damping!(ΔE, E0_curr, radius)

Apply synchrotron radiation energy damping to all particles.
Returns the damping factor used.
"""
@inline function compute_dU_dE(E0_curr::T, radius::T) where T<:AbstractFloat
    return T(4) * T(8.85e-5) * (E0_curr / T(1e9))^3 / radius
end

function apply_sr_damping!(ΔE::Vector{T}, E0_curr::T, radius::T) where T<:AbstractFloat
    ∂U_∂E = compute_dU_dE(E0_curr, radius)
    damping_factor = T(1) - ∂U_∂E

    @inbounds for i in eachindex(ΔE)
        ΔE[i] *= damping_factor
    end
    return nothing
end