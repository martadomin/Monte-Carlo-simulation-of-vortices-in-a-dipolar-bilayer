# benchmarks/stage1_2/stage1_vmc.jl
#
# One Stage I (single-layer) VMC point: R_match optimization (coarse + fine
# sweep, repo's optimize_Rmatch) then production VMC with the optimized
# Jastrow. Usage:
#   julia --project=<repo> -t <threads> stage1_vmc.jl "N=50 n=32 [key=value ...]"
#
# Keys: N, n (= n r0², total density), steps_coarse, steps_fine,
#       steps (production moves), equil (discarded moves), sk_M (S(k) shells; 0 = off)

include(joinpath(@__DIR__, "lib.jl"))
include(joinpath(REPO, "Stage1_2D_Dipol_System", "src", "wavefunction.jl"))
include(joinpath(REPO, "Stage1_2D_Dipol_System", "src", "optimization.jl"))

function main(line::AbstractString)
    p = parse_line(line)
    N      = getnum(p, "N", Int)
    n      = getnum(p, "n", Float64)
    coarse = getnum(p, "steps_coarse", Int; default=10^6)
    fine   = getnum(p, "steps_fine", Int; default=10^6)
    steps  = getnum(p, "steps", Int; default=10^7)
    equil  = getnum(p, "equil", Int; default=200 * N)
    sk_M   = getnum(p, "sk_M", Int; default=0)
    L = sqrt(N / n)

    dir = run_dir("stage1", stage1_vmc_name(N, n))
    t0 = start_run(dir, line)
    println("Stage I VMC: N=$N, n r0²=$n, L=$L"); flush(stdout)

    # Sweep files and Rmatch_optimum go to <dir>/data/results/…, where
    # Stage II's driver looks for R_match.
    R_opt = optimize_Rmatch(L, N, coarse, fine, dir)
    trial = SingleLayerTrial(; R_match=R_opt, Constants=calculate_constants(L, R_opt), sk_M)

    result, st, delta = vmc_production(trial, (A=N,), L, steps, equil)
    acc = result.acceptance_ratio
    zmax = estimator_consistency(st)
    z_drift, ok_drift = drift_check(result.energies)

    norm = N * n^(3/2)
    E_tail_per_N = 2π * n^(3/2) / sqrt(N)        # Eq. (2) tail, g₂ = 1 beyond L/2
    wall = time() - t0

    save_run(joinpath(dir, "results.jld2"),
             (; N, n, L, R_opt, steps, equil, coarse, fine, sk_M, delta),
             (; result..., stats=st, acc, zmax, z_drift, E_tail_per_N, wall); overwrite=true)

    write_summary(dir, [
        "stage" => "I", "method" => "VMC", "N" => N, "n_r0sq" => n, "L" => L,
        "R_match_opt" => R_opt,
        "E_per_N" => st.local_.mean / N, "err_per_N" => st.local_.err / N,
        "E_tail_per_N" => E_tail_per_N,
        "E_per_N_plus_tail" => st.local_.mean / N + E_tail_per_N,
        "E_over_n32_plus_tail" => (st.local_.mean + N * E_tail_per_N) / norm,
        "err_over_n32" => st.local_.err / norm,
        "E_drift_per_N" => st.drift.mean / N, "E_lap_per_N" => st.lap.mean / N,
        "estimator_max_dev_sigma" => @sprintf("%.2f %s", zmax, flag(zmax <= 3)),
        "acceptance" => @sprintf("%.3f %s", acc, flag(0.4 <= acc <= 0.6)),
        "plateau" => "B=$(st.local_.B) $(flag(st.local_.plateau_found))",
        "tau_int_sweeps" => @sprintf("%.1f", st.local_.tau_int),
        "n_indep" => @sprintf("%.0f %s", st.local_.n_indep, flag(st.local_.n_indep >= 50)),
        "halves_drift_sigma" => @sprintf("%.2f %s", z_drift, flag(ok_drift)),
        "wall_s" => round(Int, wall),
    ])
    println("Done in $(round(wall/60, digits=1)) min.")
end

main(only(ARGS))
