# """
#     Machine and beam parameter configuration.
    
#     Re-exports `setup_params()` and `generate_initial_conditions()` from utils
#     and provides convenience constructors for SimulationConfig.
# """

# """
#     make_config(params; n_turns, n_particles, nbins, use_wakefield, kwargs...)

# Convenience constructor for SimulationConfig from the params named tuple.
# """
# function make_config(params;
#                      n_turns::Int=5000,
#                      n_particles::Int=100000,
#                      nbins::Int=256,
#                      use_wakefield::Bool=true,
#                      update_η::Bool=true,
#                      update_E0::Bool=true,
#                      SR_damping::Bool=true,
#                      use_excitation::Bool=true,
#                      Rs_mult::Float64=1.0)
#     SimulationConfig(
#         params.E0, params.mass, params.voltage, params.harmonic,
#         params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
#         n_turns, use_wakefield, update_η, update_E0, SR_damping, use_excitation,
#         params.σ_E0, n_particles, nbins,
#         params.Rs * Rs_mult, params.Qr, params.freq_res
#     )
# end


"""
    Machine and beam parameter configuration.
    
    Re-exports `setup_params()` and `generate_initial_conditions()` from utils
    and provides convenience constructors for SimulationConfig.
"""

"""
    make_config(params; n_turns, n_particles, nbins, use_wakefield, kwargs...)

Convenience constructor for SimulationConfig from the params named tuple.
Supports specifying beam intensity via either `n_bunch` or `I_peak`.
If `I_peak` is given (and `n_bunch` is not), converts using `params.σ_z0` and `params.β`.
"""
function make_config(params;
                     n_turns::Int=5000,
                     n_particles::Int=100000,
                     nbins::Int=256,
                     use_wakefield::Bool=true,
                     update_η::Bool=true,
                     update_E0::Bool=true,
                     SR_damping::Bool=true,
                     use_excitation::Bool=true,
                     Rs_mult::Float64=1.0,
                     n_bunch::Float64=NaN,
                     I_peak::Float64=NaN,
                     freq_rf::Float64=NaN)

    # Determine n_bunch: explicit > I_peak conversion > params default
    local nb::Float64
    if !isnan(n_bunch)
        nb = n_bunch
    elseif !isnan(I_peak)
        β = haskey(params, :β) ? params.β : compute_β(params.E0, params.mass)
        nb = peak_current_to_n_bunch(I_peak, params.σ_z0, β)
    else
        nb = haskey(params, :n_bunch) ? params.n_bunch : 1.72e11
    end

    # Determine RF frequency: explicit override or params default
    frf = isnan(freq_rf) ? params.freq_rf : freq_rf

    SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, frf,
        n_turns, use_wakefield, update_η, update_E0, SR_damping, use_excitation,
        params.σ_E0, n_particles, nbins,
        params.Rs * Rs_mult, params.Qr, params.freq_res,
        nb
    )
end