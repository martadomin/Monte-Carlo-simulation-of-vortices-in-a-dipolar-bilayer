# benchmarks/stage1_2/stage1_dmc.jl
#
# One Stage I DMC run (quadratic DMC) guided by the optimized Jastrow of
# the matching Stage I VMC run (same N, n), which must exist. Usage:
#   julia --project=<repo> -t <threads> stage1_dmc.jl "N=100 n=64 kappa=1e-3 Nw=200 steps=1e5 equil=2e4"
#
# Keys: N, n, kappa (Δτ = kappa / n), Nw (target walkers), steps
#       (production steps), equil (discarded steps), obs_every (g(r)/S(k)
#       sampling interval, default 20), sk_M (S(k) shells; 0 = off),
#       tag (optional suffix for the folder name)

include(joinpath(@__DIR__, "lib.jl"))
include(joinpath(REPO, "Stage1_2D_Dipol_System", "src", "wavefunction.jl"))

function main(line::AbstractString)
    p = parse_line(line)
    N     = getnum(p, "N", Int)
    n     = getnum(p, "n", Float64)
    κ     = getnum(p, "kappa", Float64)
    Nw    = getnum(p, "Nw", Int; default=200)
    steps = getnum(p, "steps", Int)
    equil = getnum(p, "equil", Int)
    obs_every = getnum(p, "obs_every", Int; default=20)
    sk_M  = getnum(p, "sk_M", Int; default=0)
    tag   = get(p, "tag", "")
    L  = sqrt(N / n)
    Δτ = κ / n

    vdir = run_dir("stage1", stage1_vmc_name(N, n))
    isfile(joinpath(vdir, "results.jld2")) || error("No VMC result in $vdir — run the Stage I VMC point first.")
    vmc = load_run(joinpath(vdir, "results.jld2"); run=:last)
    R_opt, E_vmc = vmc.params.R_opt, vmc.result.stats.local_.mean

    name = "DMC_N$(N)_n$(fmtnum(n))_k$(fmtnum(κ))_Nw$(Nw)" * (isempty(tag) ? "" : "_$tag")
    dir = run_dir("stage1", name)
    t0 = start_run(dir, line)
    write(joinpath(dir, "vmc_source.txt"), vdir * "\n")
    println("Stage I DMC: N=$N, n r0²=$n, Δτ=$Δτ (κ=$κ), Nw=$Nw, steps=$steps+$equil"); flush(stdout)

    trial = SingleLayerTrial(; R_match=R_opt, Constants=calculate_constants(L, R_opt), sk_M)
    # Independent equilibrated VMC snapshots, continuing from the VMC run's final configuration.
    δ, c_eq = tune_delta(trial, vmc.result.coords, L)
    walkers = sample_configs(trial, c_eq, Nw, δ, L)

    res = dmc(trial, walkers, Nw, steps + equil, Δτ, L, E_vmc, Nw;
              num_equil=equil, quadratic=true, obs_every)
    wall = time() - t0
    d = dmc_diagnostics(res, equil, Nw, N)
    E_tail_per_N = 2π * n^(3/2) / sqrt(N)
    norm = n^(3/2)
    t_step = wall / (steps + equil) / Nw

    save_run(joinpath(dir, "results.jld2"),
             (; N, n, L, R_opt, κ, Δτ, Nw, steps, equil, obs_every, sk_M, quadratic=true, E_vmc),
             (; res..., diag=d, E_tail_per_N, wall, t_step); overwrite=true)

    write_summary(dir, [
        "stage" => "I", "method" => "DMC (quadratic)", "N" => N, "n_r0sq" => n,
        "dtau" => Δτ, "kappa" => κ, "Nw_target" => Nw, "steps" => "$steps (+$equil equil)",
        "E_per_N" => d.E_per_N, "err_per_N" => d.err_per_N,
        "E_tail_per_N" => E_tail_per_N,
        "E_per_N_plus_tail" => d.E_per_N + E_tail_per_N,
        "E_over_n32_plus_tail" => (d.E_per_N + E_tail_per_N) / norm,
        "err_over_n32" => d.err_per_N / norm,
        "E_VMC_per_N" => E_vmc / N,
        "plateau" => "B=$(d.ba.B) $(flag(d.ba.plateau_found))",
        "tau_int_steps" => @sprintf("%.1f", d.ba.tau_int),
        "n_indep" => @sprintf("%.0f %s", d.ba.n_indep, flag(d.ba.n_indep >= 50)),
        "halves_drift_sigma" => @sprintf("%.2f %s", d.z_prod, flag(d.ok_prod)),
        "walkers_mean_std" => @sprintf("%.1f ± %.1f  (min %d, max %d)", d.pop.mean, d.pop.std, d.pop.min, d.pop.max),
        "walkers_rel_dev" => @sprintf("%+.3f %s", d.pop.rel_dev, flag(d.pop.ok)),
        "wall_s" => round(Int, wall),
        "wall_per_walker_step_us" => @sprintf("%.1f", 1e6 * t_step),
    ])
    println("Done in $(round(wall/3600, digits=2)) h.")
end

main(only(ARGS))
