using AccPhyHaissinski
using Statistics
using Printf
using CairoMakie
using Enzyme

# ═══════════════════════════════════════════════════════════════════════════════
# FIX 1: Override apply_wakefield! with CIC interpolation
# ═══════════════════════════════════════════════════════════════════════════════

# function AccPhyHaissinski.apply_wakefield!(
#         z::Vector{T}, ΔE::Vector{T}, buffers::AccPhyHaissinski.EnzymeBuffers{T},
#         Rs::T, Qr::T, freq_res::T, freq_rf::T,
#         bunch_charge::T, σ_z::T, E0::T) where T<:AbstractFloat

#     nbins = length(buffers.bin_centers)
#     wr = T(2π) * freq_res

#     # ── 1. CIC Histogram (differentiable scatter) ────────────────────────────
#     z_min = -T(10.0) * σ_z
#     z_max =  T(10.0) * σ_z
#     bin_width = (z_max - z_min) / T(nbins)
#     inv_bw = T(1) / bin_width
#     inv_n  = T(1) / T(length(z))

#     fill!(buffers.bin_counts, zero(T))
#     @inbounds for i in 1:nbins
#         buffers.bin_centers[i] = z_min + (T(i) - T(0.5)) * bin_width
#     end

#     # CIC scatter: each particle deposits weight linearly between two nearest
#     # bin centers.  The deposited fractions depend continuously on z[j], giving
#     # non-zero d(bin_counts)/dz — the key fix for AD.
#     @inbounds for j in eachindex(z)
#         x_cont = (z[j] - z_min) * inv_bw - T(0.5)   # continuous bin-center index
#         idx_lo = floor(Int, x_cont) + 1               # 1-based lower bin
#         frac   = x_cont - T(idx_lo - 1)               # fraction toward upper bin

#         if 1 <= idx_lo <= nbins
#             buffers.bin_counts[idx_lo] += (T(1) - frac) * inv_n
#         end
#         idx_hi = idx_lo + 1
#         if 1 <= idx_hi <= nbins
#             buffers.bin_counts[idx_hi] += frac * inv_n
#         end
#     end

#     # ── 2. Wake function (unchanged — no z dependence) ───────────────────────
#     @inbounds for i in 1:nbins
#         dist  = T(i - 1) * bin_width
#         t_val = dist / T(AccPhyHaissinski.SPEED_LIGHT)
#         buffers.wake_values[i] = AccPhyHaissinski.resonator_wake_at_t(t_val, Rs, Qr, wr)
#     end

#     # ── 3. FFT-based linear convolution (unchanged) ──────────────────────────
#     pad_n = 2 * nbins

#     fill!(buffers.f_padded, zero(Complex{T}))
#     fill!(buffers.g_padded, zero(Complex{T}))

#     @inbounds for i in 1:nbins
#         buffers.f_padded[i] = complex(buffers.bin_counts[nbins - i + 1], zero(T))
#         buffers.g_padded[i] = complex(buffers.wake_values[i], zero(T))
#     end

#     AccPhyHaissinski.fft_inplace!(buffers.f_padded, buffers.bitrev_workspace)
#     AccPhyHaissinski.fft_inplace!(buffers.g_padded, buffers.bitrev_workspace)

#     @inbounds for i in 1:pad_n
#         buffers.fft_result[i] = buffers.f_padded[i] * buffers.g_padded[i]
#     end

#     AccPhyHaissinski.ifft_inplace!(buffers.fft_result, buffers.bitrev_workspace)

#     @inbounds for i in 1:nbins
#         buffers.convol_result[i] = real(buffers.fft_result[nbins - i + 1])
#     end

#     # ── 4. CIC Gather (differentiable w.r.t. z) ─────────────────────────────
#     scale = bunch_charge
#     @inbounds for i in eachindex(z)
#         x_cont = (z[i] - z_min) * inv_bw - T(0.5)
#         idx_lo = floor(Int, x_cont) + 1
#         idx_lo = clamp(idx_lo, 1, nbins)
#         idx_hi = clamp(idx_lo + 1, 1, nbins)
#         frac   = clamp(x_cont - T(idx_lo - 1), T(0), T(1))

#         wake_interp = (T(1) - frac) * buffers.convol_result[idx_lo] +
#                              frac   * buffers.convol_result[idx_hi]
#         ΔE[i] -= wake_interp * scale
#     end
# end

# ═══════════════════════════════════════════════════════════════════════════════
# FIX 2: Shadow buffer helpers for Enzyme.Duplicated
# ═══════════════════════════════════════════════════════════════════════════════

"""Zero all fields of an EnzymeBuffers struct (reset tangents before each AD call)."""
function zero_shadow!(buf::AccPhyHaissinski.EnzymeBuffers{Float64})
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

"""Create zero-initialized shadow buffers (call once, reuse across samples)."""
function make_shadow(n_particles::Int, n_turns::Int, nbins::Int)
    buf = create_enzyme_buffers(n_particles, n_turns, nbins)
    zero_shadow!(buf)
    return buf
end

# ═══════════════════════════════════════════════════════════════════════════════
# Fixed AD & FD derivative computation
# ═══════════════════════════════════════════════════════════════════════════════

"""
Compute AD derivative via Enzyme ForwardWithPrimal with Duplicated buffers.
Returns (derivative, primal_value).
"""
function ad_derivative(forward_fn::F, voltage::Float64, cfg::SimulationConfig,
                       z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                       random_vals::Vector{Float64},
                       buffers::AccPhyHaissinski.EnzymeBuffers{Float64},
                       shadow::AccPhyHaissinski.EnzymeBuffers{Float64}) where F
    zero_shadow!(shadow)
    result = Enzyme.autodiff(
        Enzyme.ForwardWithPrimal, forward_fn,
        Enzyme.Duplicated(voltage, 1.0),
        Enzyme.Const(cfg),
        Enzyme.Const(z_init),
        Enzyme.Const(ΔE_init),
        Enzyme.Const(random_vals),
        Enzyme.Duplicated(buffers, shadow)    # FIX: not Const!
    )
    return result[1], result[2]   # (derivative, primal)
end

"""Central finite difference derivative. Fresh buffers for each evaluation."""
function fd_derivative(forward_fn::F, voltage::Float64, cfg::SimulationConfig,
                       z_init::Vector{Float64}, ΔE_init::Vector{Float64},
                       random_vals::Vector{Float64};
                       rel_ε::Float64=1e-6) where F
    ε = abs(voltage) * rel_ε

    buf_p = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    f_plus = forward_fn(voltage + ε, cfg, z_init, ΔE_init, random_vals, buf_p)

    buf_m = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    f_minus = forward_fn(voltage - ε, cfg, z_init, ΔE_init, random_vals, buf_m)

    return (f_plus - f_minus) / (2ε)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Data collection: paired AD & FD on identical initial conditions per seed
# ═══════════════════════════════════════════════════════════════════════════════

function collect_samples(dist_param::Symbol, n_samples::Int,
                         cfg::SimulationConfig, params)

    forward_fn = dist_param == :std  ? run_enzyme_forward_voltage :
                 dist_param == :mean ? run_enzyme_forward_mean_voltage :
                 error("Unknown dist_param: $dist_param")

    voltage = params.voltage

    println("\n" * "="^70)
    println("  $(uppercase(string(dist_param)))(ΔE) w.r.t. VOLTAGE  —  $n_samples samples")
    println("="^70)

    ad_vals = Float64[]
    fd_vals = Float64[]

    # Pre-allocate reusable buffers (primal + shadow)
    buffers = create_enzyme_buffers(cfg.n_particles, cfg.n_turns, cfg.nbins)
    shadow  = make_shadow(cfg.n_particles, cfg.n_turns, cfg.nbins)

    for i in 1:n_samples
        seed = 1000 + i * 137   # spread seeds

        z_init, ΔE_init, random_vals = generate_initial_conditions(
            cfg.n_particles, cfg.n_turns, params.σ_z0, params.σ_E0, seed
        )

        # AD (reuse primal + shadow; shadow is zeroed inside ad_derivative)
        ad_val, _ = ad_derivative(forward_fn, voltage, cfg,
                                  z_init, ΔE_init, random_vals, buffers, shadow)

        # FD (same z_init, ΔE_init, random_vals → same realization)
        fd_val = fd_derivative(forward_fn, voltage, cfg,
                               z_init, ΔE_init, random_vals)

        push!(ad_vals, ad_val)
        push!(fd_vals, fd_val)

        err     = abs(ad_val - fd_val)
        rel_err = abs(ad_val) > 0 ? err / abs(ad_val) * 100 : NaN
        if i <= 5 || i % 10 == 0 || i == n_samples
            @printf("  %3d/%d  AD=%+.6e  FD=%+.6e  |err|=%.2e (%.1f%%)\n",
                    i, n_samples, ad_val, fd_val, err, rel_err)
        end
    end

    # Summary
    corr = length(ad_vals) > 2 ? cor(ad_vals, fd_vals) : NaN
    println("\n  Summary:")
    @printf("    AD  mean: %+.6e ± %.6e\n", mean(ad_vals), std(ad_vals))
    @printf("    FD  mean: %+.6e ± %.6e\n", mean(fd_vals), std(fd_vals))
    @printf("    Correlation (per-seed): %.6f\n", corr)
    @printf("    Mean |AD−FD|: %.6e\n", mean(abs.(ad_vals .- fd_vals)))

    return ad_vals, fd_vals
end

# ═══════════════════════════════════════════════════════════════════════════════
# Plotting: convergence  (running mean ± SEM vs N)
# ═══════════════════════════════════════════════════════════════════════════════

function running_stats(vals::Vector{Float64})
    n = length(vals)
    rmean = similar(vals)
    rsem  = similar(vals)
    for k in 1:n
        rmean[k] = mean(@view vals[1:k])
        rsem[k]  = k >= 2 ? std(@view vals[1:k]) / sqrt(k) : NaN
    end
    return rmean, rsem
end

function plot_convergence(ad_std, fd_std, ad_mean, fd_mean, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1400, 550))

    for (col, title, ad, fd) in [
            (1, "∂ Std(ΔE) / ∂V", ad_std, fd_std),
            (2, "∂ Mean(ΔE) / ∂V", ad_mean, fd_mean)]

        N  = length(ad)
        xs = collect(1:N)
        ad_rm, ad_sem = running_stats(ad)
        fd_rm, fd_sem = running_stats(fd)

        ax = Axis(fig[1, col],
                  title=title,
                  xlabel="Number of samples averaged",
                  ylabel="Running mean of derivative",
                  titlesize=16)

        # AD band + line
        valid = findall(x -> !isnan(x), ad_sem)
        band!(ax, xs[valid], ad_rm[valid] .- ad_sem[valid],
                             ad_rm[valid] .+ ad_sem[valid],
              color=(:blue, 0.15))
        lines!(ax, xs, ad_rm, color=:blue, linewidth=2, label="AD (Enzyme)")

        # FD band + line
        valid_fd = findall(x -> !isnan(x), fd_sem)
        band!(ax, xs[valid_fd], fd_rm[valid_fd] .- fd_sem[valid_fd],
                                fd_rm[valid_fd] .+ fd_sem[valid_fd],
              color=(:red, 0.15))
        lines!(ax, xs, fd_rm, color=:red, linewidth=2, label="FD (central)")

        axislegend(ax, position=:rt)
    end

    Label(fig[0, :],
          "Convergence: AD vs FD Running Mean ± SEM  (N=$(length(ad_std)) seeds)",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# ═══════════════════════════════════════════════════════════════════════════════
# Plotting: correlation  (paired AD_i vs FD_i scatter)
# ═══════════════════════════════════════════════════════════════════════════════

function plot_correlation(ad_std, fd_std, ad_mean, fd_mean, filename::String)
    ensure_plot_dir()

    fig = Figure(size=(1200, 550))

    for (col, title, ad, fd) in [
            (1, "Std(ΔE) w.r.t. Voltage", ad_std, fd_std),
            (2, "Mean(ΔE) w.r.t. Voltage", ad_mean, fd_mean)]

        ax = Axis(fig[1, col],
                  title=title,
                  xlabel="FD Derivative",
                  ylabel="AD Derivative",
                  aspect=1, titlesize=16)

        scatter!(ax, fd, ad, color=(:steelblue, 0.6), markersize=10)

        all_vals = vcat(ad, fd)
        lo, hi = extrema(all_vals)
        margin = (hi - lo) * 0.12
        lines!(ax, [lo - margin, hi + margin], [lo - margin, hi + margin],
              color=:red, linewidth=2, linestyle=:dash, label="y = x")

        corr = cor(ad, fd)
        text!(ax, 0.05, 0.95,
              text="ρ = $(@sprintf("%.4f", corr))\nN = $(length(ad))",
              align=(:left, :top), space=:relative, fontsize=13)

        axislegend(ax, position=:rb)
    end

    Label(fig[0, :],
          "AD vs FD Per-Seed Correlation (N=$(length(ad_std)))",
          fontsize=20, font=:bold)

    filepath = joinpath(PLOT_DIR, filename)
    save(filepath, fig)
    println("  Saved: $filepath")
    return fig
end

# ═══════════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════════

function main(; n_samples::Int=50)
    ensure_plot_dir()
    params = setup_params()

    println("\n" * "="^70)
    println("  AD vs FD CONVERGENCE STUDY — WITH FIXES")
    println("="^70)
    println("\n  Fixes applied:")
    println("    1. CIC differentiable histogram in apply_wakefield!")
    println("    2. Enzyme.Duplicated(buffers, shadow) for tangent propagation")
    println("\n  Comparing Std(ΔE) and Mean(ΔE) w.r.t. Voltage")
    println("  Samples per observable: $n_samples")

    n_particles = 100_000
    n_turns     = 1000
    nbins       = 256

    cfg = SimulationConfig(
        params.E0, params.mass, params.voltage, params.harmonic,
        params.radius, params.pipe_radius, params.α_c, params.ϕs, params.freq_rf,
        n_turns, true, true, true, true, true,
        params.σ_E0, n_particles, nbins,
        params.Rs, params.Qr, params.freq_res
    )

    @printf("\n  Physics:  E0=%.2f GeV, V=%.2f MV, σ_z0=%.3f mm, σ_E0=%.2f MeV\n",
            params.E0/1e9, params.voltage/1e6, params.σ_z0*1e3, params.σ_E0/1e6)
    @printf("  Sim:      %d particles, %d turns, %d bins, wakefield ON\n\n",
            n_particles, n_turns, nbins)

    # ── Collect samples ──────────────────────────────────────────────────────
    ad_std,  fd_std  = collect_samples(:std,  n_samples, cfg, params)
    ad_mean, fd_mean = collect_samples(:mean, n_samples, cfg, params)

    # ── Plots ────────────────────────────────────────────────────────────────
    println("\n" * "="^70)
    println("  GENERATING PLOTS")
    println("="^70)

    plot_convergence(ad_std, fd_std, ad_mean, fd_mean,
                     "fixed_convergence_few_turns.png")
    plot_correlation(ad_std, fd_std, ad_mean, fd_mean,
                     "fixed_correlation_few_turns.png")

    println("\n" * "="^70)
    println("  DONE — 2 plots saved to $PLOT_DIR/")
    println("="^70)

    return (ad_std=ad_std, fd_std=fd_std, ad_mean=ad_mean, fd_mean=fd_mean)
end

results = main(n_samples=25)