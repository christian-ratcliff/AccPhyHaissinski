"""
    RF cavity kick.
"""

"""
    rf_kick!(z, ΔE, rf_factor, ϕs, voltage, sin_ϕs)

Apply the RF cavity energy kick to all particles.
"""
function rf_kick!(z::Vector{T}, ΔE::Vector{T}, rf_factor::T, ϕs::T,
                  voltage::T, sin_ϕs::T) where T<:AbstractFloat
    @inbounds for i in eachindex(z)
        ϕ_val = -z[i] * rf_factor + ϕs
        ΔE[i] += voltage * (sin(ϕ_val) - sin_ϕs)
    end
    return nothing
end