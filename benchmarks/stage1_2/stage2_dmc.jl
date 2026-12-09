# benchmarks/stage1_2/stage2_dmc.jl
#
# One Stage II DMC run (quadratic DMC) guided by the optimized trial
# function of the matching Stage II VMC run (same N, n, h). Usage:
#   julia --project=<repo> -t <threads> stage2_dmc.jl "N=64 n=1 h=0.4 dtau_factor=0.5 Nw=200 steps=1e5 equil=2e4"
#
# Keys: N, n (total), h, and EITHER dtau_factor (× Δτ_tuned stored by the
#       VMC run) OR dtau (absolute), Nw, steps, equil, obs_every, tag,
#       r_min, d_shoot, tol_shoot (must match the VMC run; defaults do)

include(joinpath(@__DIR__, "lib.jl"))
include(joinpath(REPO, "Stage2_Bilayer_Dipolar_Bosons", "src", "wavefunction.jl"))

function main(line::AbstractString)
    p = parse_line(line)
    N     = getnum(p, "N", Int)
    n     = getnum(p, "n", Float64)
    h     = getnum(p, "h", Float64)
    Nw    = getnum(p, "Nw", Int; default=200)
    steps = getnum(p, "steps", Int)
    equil = getnum(p, "equil", Int)
    obs_every = getnum(p, "obs_every", Int; default=20)
    tag   = get(p, "tag", "")
    L = sqrt(N / n)

    vdir = run_dir("stage2", stage2_vmc_name(N, n, h))
    isfile(joinpath(vdir, "results.jld2")) || error("No VMC result in $vdir — run the Stage II VMC point first.")
    vmc = load_run(joinpath(vdir, "results.jld2"); run=:last)
    vp = vmc.params
    E_vmc = vmc.result.stats.local_.mean

    if haskey(p, "dtau")
        Δτ = getnum(p, "dtau", Float64); dt_label = "dt$(fmtnum(Δτ))"
    else
        f = getnum(p, "dtau_factor", Float64)
        Δτ = f * vmc.result.Δτ_tuned; dt_label = "f$(fmtnum(f))"
    end

    name = "DMC_N$(N)_n$(fmtnum(n))_h$(fmtnum(h))_$(dt_label)_Nw$(Nw)" * (isempty(tag) ? "" : "_$tag")
    dir = run_dir("stage2", name)
    t0 = start_run(dir, line)
    write(joinpath(dir, "vmc_source.txt"), vdir * "\n")
    println("Stage II DMC: N=$N, n r0²=$n, h=$h, Δτ=$Δτ, Nw=$Nw, steps=$steps+$equil"); flush(stdout)

    fAB = build_fAB(h, vp.R0_opt, vp.r_min, vp.Δs, vp.tol, n, N)
    fAB === nothing && error("build_fAB failed at R0_opt = $(vp.R0_opt)")
    _, _, itp_u, itp_up, itp_upp, eb_box = fAB
    trial = BilayerTrial(; R_match=vp.R_match, Constants=calculate_constants(L, vp.R_match),
                         R0=vp.R0_opt, itp_u, itp_up, itp_upp, h)

    δ, c_eq = tune_delta(trial, vmc.result.coords, L)
    walkers = sample_configs(trial, c_eq, Nw, δ, L)
    res = dmc(trial, walkers, Nw, steps + equil, Δτ, L, E_vmc, Nw;
              num_equil=equil, quadratic=true, obs_every)
    wall = time() - t0
    d = dmc_diagnostics(res, equil, Nw, N)
    E_tail_per_N = tail_energy(n, N, h)
    t_step = wall / (steps + equil) / Nw

    save_run(joinpath(dir, "results.jld2"),
             (; N, n, h, L, R_match=vp.R_match, R0_opt=vp.R0_opt, Δτ, Nw, steps, equil, obs_every,
                quadratic=true, E_vmc),
             (; res..., diag=d, E_tail_per_N, eb_box, wall, t_step); overwrite=true)

    write_summary(dir, [
        "stage" => "II", "method" => "DMC (quadratic)", "N" => N, "n_r0sq_total" => n, "h" => h,
        "dtau" => Δτ, "dtau_tuned" => vmc.result.Δτ_tuned, "Nw_target" => Nw,
        "steps" => "$steps (+$equil equil)",
        "E_per_N" => d.E_per_N, "err_per_N" => d.err_per_N,
        "E_tail_per_N" => E_tail_per_N,
        "E_per_N_plus_tail" => d.E_per_N + E_tail_per_N,
        "eps_b_box(psi'(L/2)=0)" => eb_box,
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
