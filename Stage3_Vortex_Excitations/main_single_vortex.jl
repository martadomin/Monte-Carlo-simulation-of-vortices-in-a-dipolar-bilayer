# Stage3_Vortex_Excitations/main_single_vortex.jl
#
# Single-layer vortex benchmark, rung 3: E_v(N) = E(l) - E(0) against ln L.
# Slope must be π n l² (n = nr0_sq, energies in ħ²/(m r₀²)).
#   julia --project=. -t auto Stage3_Vortex_Excitations/main_single_vortex.jl [config file]

include(joinpath(@__DIR__, "..", "common", "src", "CommonCore.jl"))
include(joinpath(@__DIR__, "..", "Stage1_2D_Dipol_System", "src", "wavefunction.jl"))
include(joinpath(@__DIR__, "..", "Stage1_2D_Dipol_System", "src", "optimization.jl"))
include(joinpath(@__DIR__, "src", "wavefunction.jl"))
include(joinpath(@__DIR__, "src", "wavefunction_single.jl"))
include(joinpath(@__DIR__, "src", "loaders.jl"))
include(isempty(ARGS) ? joinpath(@__DIR__, "config_single.jl") : abspath(ARGS[1]))
using Printf

"Weighted straight-line fit y = c + s·x → (c, σ_c, s, σ_s, χ²)."
function line_fit(x, y, σ)
    w = 1 ./ σ.^2
    S, Sx, Sy = sum(w), sum(w .* x), sum(w .* y)
    Sxx, Sxy = sum(w .* x.^2), sum(w .* x .* y)
    D = S*Sxx - Sx^2
    c, s = (Sxx*Sy - Sx*Sxy)/D, (S*Sxy - Sx*Sy)/D
    return (; c, σ_c=sqrt(Sxx/D), s, σ_s=sqrt(S/D), χ2=sum(w .* (y .- c .- s .* x).^2))
end

"DMC at every Δτ for one (N, l); returns the Δτ → 0 total energy."
function run_point(N::Int, l::Int)
    L = sqrt(N / nr0_sq)
    isfile(result_path(stage1_dir, "Rmatch_optimum", (N=N, L=L))) ||
        optimize_Rmatch(L, N, num_steps_Rmatch, num_steps_Rmatch, stage1_dir)
    R_match = load_Rmatch(stage1_dir, N, L)
    base  = SingleLayerTrial(; R_match, Constants=calculate_constants(L, R_match))
    trial = VortexSingleTrial(; base, l=Float64(l), x_vortex=L/2, y_vortex=L/2)

    δ, c = tune_delta(trial, init_random_config((A=N,), L), L)
    walkers = sample_configs(trial, c, num_walkers, δ, L; equil_sweeps=1000)
    E_vmc = mean(energy_estimators(trial, w, L).E_total_local for w in walkers)

    E, σ = Float64[], Float64[]
    for Δτ in Δτ_vals
        num_equil = round(Int, τ_equil/Δτ)
        res = dmc(trial, walkers, num_walkers, num_equil + round(Int, τ_prod/Δτ), Δτ, L, E_vmc, num_walkers;
                  num_equil, num_bins, obs_every=max(1, round(Int, τ_obs/Δτ)), drift_cap=true)
        Im, Im_err, _ = blocked_mean_error(res.observables.E_imag)
        push!(E, res.E_dmc); push!(σ, res.E_dmc_err)
        @printf("RESULT N=%d l=%d Δτ=%g  E=%.4f ± %.4f  Im E_L=%.4f ± %.4f  walkers=%.0f\n",
                N, l, Δτ, res.E_dmc, res.E_dmc_err, Im, Im_err, mean(res.Nw_history[num_equil+1:end]))
        flush(stdout)
        save_run(result_path(stage_dir, "DMC_single_vortex", (N=N, nr0sq=nr0_sq, l=l, dtau=Δτ)),
                 (; N, nr0_sq, l, L, R_match, Δτ, num_walkers, τ_equil, τ_prod, E_vmc),
                 (; res..., E_imag=Im, E_imag_err=Im_err))
    end
    fit = line_fit(Δτ_vals, E, σ)
    return (; L, E=fit.c, σ=fit.σ_c, χ2=fit.χ2)
end

results = Dict((N, l) => run_point(N, l) for (N, l) in points)

println("\n=== E_v(N) = E(l) - E(0), Δτ → 0 ===")
a = 1/sqrt(nr0_sq)      # core-energy convention: E_v = πnl² ln(L/a) + E_c, a = n^(-1/2)
for l in sort(unique(last.(points)))
    l == 0 && continue
    Ns = sort([N for (N, ll) in points if ll == l])
    x  = [log(results[(N, l)].L / a) for N in Ns]
    Ev = [results[(N, l)].E - results[(N, 0)].E for N in Ns]
    σ  = [hypot(results[(N, l)].σ, results[(N, 0)].σ) for N in Ns]
    for i in eachindex(Ns)
        @printf("RESULT l=%d N=%d  E_v=%.4f ± %.4f\n", l, Ns[i], Ev[i], σ[i])
    end
    length(Ns) < 2 && continue
    f = line_fit(x, Ev, σ)
    @printf("RESULT l=%d slope=%.3f ± %.3f (expected %.3f)  E_c=%.3f ± %.3f  χ²=%.2f (%d dof)\n",
            l, f.s, f.σ_s, π*nr0_sq*l^2, f.c, f.σ_c, f.χ2, length(Ns) - 2)
end
