# Stage3_Vortex_Excitations/src/wavefunction_single.jl
#
# Single layer with one vortex (Stage III, step 1): Stage1's trial times the
# one-body core amplitude f_l(r) = sin(πr/L)^|l|, fixed Feynman-Onsager phase.
# Needs Stage1's SingleLayerTrial and u_vortex* (wavefunction.jl) included first.

"""
    VortexSingleTrial(; base, l, x_vortex, y_vortex)

Wraps a Stage1 `SingleLayerTrial` and adds the vortex on top of its
estimators, so l = 0 gives back Stage1's numbers exactly.
"""
struct VortexSingleTrial <: TrialWavefunction
    base::SingleLayerTrial
    l::Float64
    x_vortex::Float64
    y_vortex::Float64
end
VortexSingleTrial(; base, l, x_vortex, y_vortex) = VortexSingleTrial(base, l, x_vortex, y_vortex)

"Minimum-image displacement from the core and its length."
function core_vector(trial::VortexSingleTrial, x::Float64, y::Float64, L::Float64)
    dx = get_periodic_difference(x, trial.x_vortex, L)
    dy = get_periodic_difference(y, trial.y_vortex, L)
    return dx, dy, max(sqrt(dx^2 + dy^2), 1e-8)
end

function logpsi(trial::VortexSingleTrial, coords::NamedTuple, L::Float64)::Float64
    logΨ = logpsi(trial.base, coords, L)
    for (x, y) in zip(coords.A.x, coords.A.y)
        logΨ += u_vortex(core_vector(trial, x, y, L)[3], trial.l, L)
    end
    return logΨ
end

function Δlogpsi(trial::VortexSingleTrial, coords::NamedTuple, species::Symbol,
                  id::Int, x_new::Float64, y_new::Float64, L::Float64)::Float64
    r_old = core_vector(trial, coords.A.x[id], coords.A.y[id], L)[3]
    r_new = core_vector(trial, x_new, y_new, L)[3]
    return Δlogpsi(trial.base, coords, species, id, x_new, y_new, L) +
           u_vortex(r_new, trial.l, L) - u_vortex(r_old, trial.l, L)
end

"Phase potential V_ph = (l²/2) Σ_i 1/r_i², r_i = minimum-image distance to the core."
function phase_potential(trial::VortexSingleTrial, coords::NamedTuple, L::Float64)::Float64
    V = 0.0
    for (x, y) in zip(coords.A.x, coords.A.y)
        V += 0.5 * trial.l^2 / core_vector(trial, x, y, L)[3]^2
    end
    return V
end

"""
    energy_estimators(trial::VortexSingleTrial, coords, L) -> NamedTuple

Stage1's fields plus `E_phase` = V_ph and `E_imag` = Im E_L = -Σ ∇Ω·G.
With g the Stage1 drift and G = g + ∇u, each particle adds
-½(∇²u + |∇u|² + 2∇u·g) to the local kinetic energy.

At the core |∇u|² cancels V_ph, but the cross term leaves E_L ≃ -|l| r̂·g/r:
finite for one particle, an integrable 1/r (finite variance, since |Ψ|² ~ r^2|l|)
once there are interactions.
"""
function energy_estimators(trial::VortexSingleTrial, coords::NamedTuple, L::Float64)
    est = energy_estimators(trial.base, coords, L)
    x, y = coords.A.x, coords.A.y
    gx, gy = est.drift.A.x, est.drift.A.y
    Gx, Gy = copy(gx), copy(gy)
    ΔG2 = Δlap = E_phase = E_imag = 0.0

    @inbounds for i in eachindex(x)
        dx, dy, r = core_vector(trial, x[i], y[i], L)
        up = u_vortex_prime(r, trial.l, L)
        ux, uy = up * dx/r, up * dy/r
        ΔG2  += up^2 + 2 * (ux*gx[i] + uy*gy[i])
        Δlap += u_vortex_second(r, trial.l, L) + up/r
        E_phase += 0.5 * trial.l^2 / r^2
        Gx[i] += ux; Gy[i] += uy
        E_imag -= trial.l * (-dy*Gx[i] + dx*Gy[i]) / r^2     # ∇Ω = l φ̂/r
    end

    ΔE_kin = -0.5 * (ΔG2 + Δlap)
    return (; drift = (A = (x = Gx, y = Gy),),
              E_total_local     = est.E_total_local + ΔE_kin + E_phase,
              E_total_drift     = est.E_total_drift + 0.5 * ΔG2 + E_phase,
              E_total_laplacian = est.E_total_laplacian - 0.25 * Δlap + E_phase,
              E_kinetic         = est.E_kinetic + ΔE_kin,
              E_interaction     = est.E_interaction,
              E_phase, E_imag)
end

# ── observables: Stage1's, plus n(r) around the core and Im E_L ───────

mutable struct VortexSingleObservables
    base::SingleLayerObservables
    nr::Vector{Float64}          # counts vs distance to the core, r < L/2
    E_imag::Vector{Float64}      # Im E_L of every recorded configuration
    n_samples::Int
end

init_observables(trial::VortexSingleTrial, num_bins::Int) =
    VortexSingleObservables(init_observables(trial.base, num_bins), zeros(num_bins), Float64[], 0)

function record_observables!(trial::VortexSingleTrial, obs::VortexSingleObservables,
                             coords::NamedTuple, L::Float64)
    record_observables!(trial.base, obs.base, coords, L)
    num_bins = length(obs.nr)
    for (x, y) in zip(coords.A.x, coords.A.y)
        r = core_vector(trial, x, y, L)[3]
        r < L/2 && (obs.nr[floor(Int, r / (L/2) * num_bins) + 1] += 1)
    end
    push!(obs.E_imag, energy_estimators(trial, coords, L).E_imag)
    obs.n_samples += 1
end

"""
    core_density(obs, L) -> (r, n_r)

Density around the core from the accumulated counts (exact annulus areas).
From a DMC run this is the MIXED estimator, not the pure one.
"""
function core_density(obs::VortexSingleObservables, L::Float64)
    num_bins = length(obs.nr)
    dr = (L/2) / num_bins
    r = [(b - 0.5) * dr for b in 1:num_bins]
    return r, [obs.nr[b] / (obs.n_samples * π * dr^2 * (2b - 1)) for b in 1:num_bins]
end
