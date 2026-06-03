"""
    Longitudinal phase advance (drift in longitudinal phase space).
"""

"""
    phase_advance!(z, ΔE, η, harmonic, β, E0, rf_factor, ϕs, mass, α_c, update_η)

Apply longitudinal phase advance. Optionally uses per-particle η when `update_η=true`.
"""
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