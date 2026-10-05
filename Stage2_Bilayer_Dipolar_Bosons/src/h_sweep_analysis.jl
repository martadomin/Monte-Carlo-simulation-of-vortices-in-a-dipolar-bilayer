# Stage2_Bilayer_Dipolar_Bosons/src/h_sweep_analysis.jl
#
# Shared data assembly for the h-dependence figures (Fig1, Fig1_inset).
# Kept separate from optimization.jl since this is post-hoc analysis of
# already-saved results, not something that runs a simulation.

using Interpolations

"""
    load_h_sweep(N, nr0sq, h_vals, stage_dir) -> (h_found, E_corr_vals, err_vals)

Loads each h's saved R0_optimum result, adds the tail correction, and
returns only the h values that were actually found (skipping any missing
with a warning) — so callers never need to handle NaN/missing themselves.
"""
function load_h_sweep(N::Int, nr0sq::Float64, h_vals::Vector{Float64}, stage_dir::String)
    h_found, E_corr_vals, err_vals = Float64[], Float64[], Float64[]
    for h in h_vals
        path = result_path(stage_dir, "R0_optimum", (N=N, nr0sq=nr0sq, h=h))
        if !isfile(path)
            @warn "No saved R0_optimum for h=$h — skipping"
            continue
        end
        r = load_run(path; run=:last).result
        push!(h_found, h)
        push!(E_corr_vals, r.E_opt + tail_energy(nr0sq, N, h))
        push!(err_vals, r.err_opt)
    end
    return h_found, E_corr_vals, err_vals
end

"""
    single_layer_reference(N, nr0sq, stage1_dir) -> Float64

Loads Stage1's production VMC result for a single layer at density
nr0sq/2 with N÷2 particles — the h→∞ decoupled-layers limit — and returns
its tail-corrected E/N. Returns NaN (with a warning) if not found.

Stage1's tail_energy(N) = 2π/√N is in units of E/N/(nr0²)^{3/2} (that's
how Stage1's plots are normalized), so it's multiplied back by
(nr0sq_half)^{3/2} here to add it to a plain E/N.
"""
function single_layer_reference(N::Int, nr0sq::Float64, stage1_dir::String)::Float64
    N_half, nr0sq_half = N ÷ 2, nr0sq / 2
    path = result_path(stage1_dir, "VMC", (N=N_half, nr0sq=nr0sq_half))
    if !isfile(path)
        @warn "No saved single-layer reference at $path"
        return NaN
    end
    r = load_run(path; run=:last).result
    return r.avg_energy / N_half + tail_energy(N_half) * nr0sq_half^(3/2)
end

"""
    exact_binding_energy_interp(stage_dir, h_vals, L, r_min, Δ_shoot, tol_shoot;
                                n_grid=41) -> interpolant ε_b(h)

Dimer binding energy ε_b(h) on a grid spanning h_vals, from the shooting
method with ψ'(L/2) = 0 (same convention as build_fAB's energy_b_phys).
The table is cached under kind="dimer_binding_energy" and only recomputed
when the cached grid doesn't cover the requested h range. Returns a linear
interpolant — call it directly, e.g. eb.(h_vals).
"""
function exact_binding_energy_interp(stage_dir::String, h_vals::Vector{Float64}, L::Float64,
                                     r_min::Float64, Δ_shoot::Float64, tol_shoot::Float64;
                                     n_grid::Int=41)
    h_lo, h_hi = extrema(h_vals)
    path = result_path(stage_dir, "dimer_binding_energy", (L=L,))

    cached = isfile(path) ? load_run(path; run=:last).result : nothing
    if cached !== nothing && first(cached.h_vals) <= h_lo && last(cached.h_vals) >= h_hi
        h_grid, eb_grid = cached.h_vals, cached.eb_vals
    else
        println("Computing dimer binding energy table on $n_grid h points in [$h_lo, $h_hi]...")
        h_grid  = collect(LinRange(h_lo, h_hi, n_grid))
        eb_grid = similar(h_grid)
        @threads for i in eachindex(h_grid)
            Δ_h = min(Δ_shoot, h_grid[i]^(3/2) / 20.0)
            eb_grid[i] = find_energy_b(r_min, h_grid[i], L/2, Δ_h, tol_shoot)
        end
        save_run(path, (; r_min, Δ_shoot, tol_shoot, L), (; h_vals=h_grid, eb_vals=eb_grid); overwrite=true)
    end
    return linear_interpolation(h_grid, eb_grid; extrapolation_bc=Flat())
end

"""
    load_h_sweep_dmc(N, nr0sq, h_vals, stage_dir) -> (h_found, E_corr_vals, err_vals)

Same as load_h_sweep, but reads the extrapolated DMC result (kind="DMC",
saved by num_walkers_convergence.jl) instead of the VMC optimum — the
tail correction is added here too, exactly as for VMC, since it wasn't
part of the DMC extrapolation itself.
"""
function load_h_sweep_dmc(N::Int, nr0sq::Float64, h_vals::Vector{Float64}, stage_dir::String)
    h_found, E_corr_vals, err_vals = Float64[], Float64[], Float64[]
    for h in h_vals
        path = result_path(stage_dir, "DMC", (N=N, nr0sq=nr0sq, h=h))
        if !isfile(path)
            @warn "No saved DMC result for h=$h — skipping"
            continue
        end
        r = load_run(path; run=:last).result
        push!(h_found, h)
        push!(E_corr_vals, r.E_extrapolated + tail_energy(nr0sq, N, h))
        push!(err_vals, r.E_extrapolated_err)
    end
    return h_found, E_corr_vals, err_vals
end