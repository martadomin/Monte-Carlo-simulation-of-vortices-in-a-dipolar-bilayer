function move_one_part(coords::NamedTuple, delta::Float64, L::Float64)
    species, id = random_particle(coords)
    x_old, y_old = coords[species].x[id], coords[species].y[id]
    x_new = wrap_position(x_old + rand()*2*delta - delta, L)
    y_new = wrap_position(y_old + rand()*2*delta - delta, L)
    return species, id, x_new, y_new
end

function move_all_part(coords::NamedTuple, delta::Float64, L::Float64)
    return map(coords) do c
        (x = wrap_position.(c.x .+ randn(length(c.x)) .* delta, L),
         y = wrap_position.(c.y .+ randn(length(c.y)) .* delta, L))
    end
end

"""
    tune_delta(trial, coords, L; kwargs...) -> (delta, coords)

Tunes the Metropolis step size to achieve target acceptance ratio (~50%),
using single-particle moves and `Δlogpsi(trial, ...)`. Does not mutate
`coords` — works on and returns its own copy.
"""
function tune_delta(trial::TrialWavefunction, coords::NamedTuple, L::Float64;
    target_ratio::Float64 = 0.5, num_tune_steps::Int = 10^4, block_size::Int = 100)

    coords = copy_coords(coords)
    delta = 0.1 * L

    for _ in 1:num_tune_steps÷block_size
        accepted = 0
        for _ in 1:block_size
            species, id, x_new, y_new = move_one_part(coords, delta, L)
            Δlog_weight = 2 * Δlogpsi(trial, coords, species, id, x_new, y_new, L)
            if log(rand()) < Δlog_weight
                coords[species].x[id] = x_new
                coords[species].y[id] = y_new
                accepted += 1
            end
        end
        ratio = accepted / block_size
        delta *= (ratio + 1e-2) / target_ratio
        delta  = clamp(delta, 1e-6, L/2)
    end
    return delta, coords
end

"""
    sample_configs(trial, coords, n_configs, delta, L;
                   equil_sweeps=100, sweeps_between=10) -> Vector{NamedTuple}

Draws `n_configs` configurations from |Ψ_T|² by single-particle Metropolis
starting at `coords`: `equil_sweeps` sweeps of equilibration, then one
snapshot every `sweeps_between` sweeps (1 sweep = one attempted move per
particle). Used to give each DMC walker its own equilibrated, decorrelated
starting point instead of copies of one configuration. Only Δlogpsi is
evaluated, so this is much cheaper than running `metropolis`.
"""
function sample_configs(trial::TrialWavefunction, coords::NamedTuple, n_configs::Int,
                        delta::Float64, L::Float64;
                        equil_sweeps::Int=100, sweeps_between::Int=10)
    c = copy_coords(coords)
    sweep = num_particles(c)

    function advance!(n_moves)
        for _ in 1:n_moves
            species, id, x_new, y_new = move_one_part(c, delta, L)
            if log(rand()) < 2 * Δlogpsi(trial, c, species, id, x_new, y_new, L)
                c[species].x[id] = x_new
                c[species].y[id] = y_new
            end
        end
    end

    advance!(equil_sweeps * sweep)
    configs = Vector{NamedTuple}(undef, n_configs)
    for k in 1:n_configs
        advance!(sweeps_between * sweep)
        configs[k] = copy_coords(c)
    end
    return configs
end

"""
    metropolis(trial, counts, num_steps, delta, L; kwargs...) -> NamedTuple

Runs the Metropolis VMC loop for any TrialWavefunction, any number of
species. `counts` gives the particle count per species, e.g. `(A=30, B=30)`
for a two-species system or `(A=60,)` for one — see trial_wavefunction.jl
for the interface `trial` must implement.

Energies and observables are measured once every `measure_every` steps —
by default once per sweep (one attempted move per particle) for
single-particle moves, every step for all-particle moves. Consecutive
single-particle steps differ by at most one particle, so measuring every
step only adds O(N²) work per step for almost no new information; the
blocking analysis downstream handles whatever correlation remains between
sweeps. `num_steps` still counts individual moves.

# Returns
NamedTuple with fields: energies, energies_drift, energies_laplacian (one
entry per measurement), E_tot, E_sq, E_drift, E_laplacian, E_kin, E_int,
acceptance_ratio, measure_every, coords, observables (stage-defined — see
init_observables/record_observables!).
"""
function metropolis(trial::TrialWavefunction, counts::NamedTuple, num_steps::Int,
    delta::Float64, L::Float64;
    coords_init::Union{NamedTuple, Nothing} = nothing,
    final_energy_plot::Bool = false, plot_every::Int = 100,
    progress::Bool = true, num_bins::Int = 100, move_all::Bool = false,
    measure_every::Int = move_all ? 1 : sum(values(counts)))

    num_part = sum(values(counts))
    acceptance_count   = 0
    energies           = Float64[]
    energies_drift     = Float64[]
    energies_laplacian = Float64[]
    energy_plot        = Float64[]
    step_plot          = Int[]
    E_tot = E_sq = E_kin = E_int = E_drift_tot = E_laplacian_tot = 0.0
    n_samples = 0
    last_plot_step = 0
    obs = init_observables(trial, num_bins)

    coords = isnothing(coords_init) ? init_random_config(counts, L) : copy_coords(coords_init)

    @assert !isnan(energy_estimators(trial, coords, L).E_total_local) "Initial configuration produced NaN energy. Re-initialize."
    log_weight_current = move_all ? logpsi(trial, coords, L) : 0.0
    progress_bar = progress ? Progress(num_steps; desc="Running Metropolis N=$num_part...", showspeed=true) : nothing

    for i in 1:num_steps
        progress && next!(progress_bar)

        if move_all
            coords_new = move_all_part(coords, delta, L)
            log_weight_new = logpsi(trial, coords_new, L)
            Δlog_weight = 2 * (log_weight_new - log_weight_current)
        else
            species, id, x_new, y_new = move_one_part(coords, delta, L)
            Δlog_weight = 2 * Δlogpsi(trial, coords, species, id, x_new, y_new, L)
        end

        if log(rand()) < Δlog_weight
            if move_all
                coords = coords_new
                log_weight_current = log_weight_new
            else
                coords[species].x[id] = x_new
                coords[species].y[id] = y_new
            end
            acceptance_count += 1
        end

        i % measure_every == 0 || continue

        est = energy_estimators(trial, coords, L)
        if isnan(est.E_total_local)
            @warn "NaN detected at step $i"
            continue
        end

        push!(energies, est.E_total_local); push!(energies_drift, est.E_total_drift)
        push!(energies_laplacian, est.E_total_laplacian)
        E_tot += est.E_total_local; E_sq += est.E_total_local^2
        E_kin += est.E_kinetic; E_int += est.E_interaction
        E_drift_tot += est.E_total_drift; E_laplacian_tot += est.E_total_laplacian
        n_samples += 1

        record_observables!(trial, obs, coords, L)

        if i - last_plot_step >= plot_every
            push!(step_plot, i); push!(energy_plot, est.E_total_drift / num_part)
            last_plot_step = i
        end
    end

    println("Acceptance ratio: ", acceptance_count / num_steps)

    if final_energy_plot
        p1 = plot(step_plot, energy_plot; xlabel="Step", ylabel="E/N (drift estimator)",
                  title="Energy evolution", legend=false, lw=2)
        display(p1)
        println("\n>>> Press ENTER to continue..."); readline()
    end

    return (; energies, energies_drift, energies_laplacian,
              E_tot=E_tot/n_samples, E_sq=E_sq/n_samples,
              E_drift=E_drift_tot/n_samples, E_laplacian=E_laplacian_tot/n_samples,
              E_kin=E_kin/n_samples, E_int=E_int/n_samples,
              acceptance_ratio=acceptance_count/num_steps, measure_every,
              coords, observables=obs)
end

"""
    tune_delta_dmc(trial, coords, L; D=0.5, target_ratio=0.5,
                    num_sweep_steps=10^4, max_iters=20) -> (delta_opt, Δτ_DMC, acceptance)

Tunes the Metropolis step size for ALL-PARTICLE moves (move_all=true),
matching DMC's diffusion step where every particle moves simultaneously —
deliberately distinct from tune_delta, which calibrates single-particle
moves for standard VMC. Adjusts `delta` multiplicatively toward
`target_ratio` acceptance, same style as tune_delta, rather than sweeping
a fixed hardcoded list — so it adapts automatically across different
densities/box sizes instead of needing a hand-tuned range per nr0_sq.

Converts the tuned step size to a DMC time step: move_all_part displaces
each coordinate by N(0, δ²), DMC diffusion by N(0, 2DΔτ) → Δτ = δ²/(2D).
"""
function tune_delta_dmc(trial::TrialWavefunction, coords::NamedTuple, L::Float64;
                         D::Float64=0.5, target_ratio::Float64=0.5,
                         num_sweep_steps::Int=10^4, max_iters::Int=20)

    delta = 0.1 * L
    acceptance = 0.0

    for iter in 1:max_iters
        result = metropolis(trial, (; (species => length(coords[species].x) for species in species_names(coords))...),
                             num_sweep_steps, delta, L;
                             coords_init=coords, progress=false, move_all=true)
        acceptance = result.acceptance_ratio
        println("Iter $iter: δ = $(round(delta, sigdigits=4)) → acceptance = $(round(acceptance*100, digits=2))%")

        abs(acceptance - target_ratio) < 0.02 && break
        delta *= (acceptance + 1e-2) / target_ratio
        delta = clamp(delta, 1e-6, L/2)
    end

    delta_opt = delta
    Δτ_DMC = delta_opt^2 / (2 * D)
    return delta_opt, Δτ_DMC, acceptance
end