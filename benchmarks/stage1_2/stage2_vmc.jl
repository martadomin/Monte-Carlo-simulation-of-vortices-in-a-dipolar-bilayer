# benchmarks/stage1_2/stage2_vmc.jl
#
# One Stage II (bilayer) VMC point: R0 optimization of the interlayer
# Jastrow (repo's optimize_R0, f_AB from the dimer shooting method), then
# production VMC, then the all-particle-move step tuning whose Δτ the DMC
# runs scale from. Needs the Stage I VMC run with N/2 particles at n/2
# (same L) for R_match. Usage:
#   julia --project=<repo> -t <threads> stage2_vmc.jl "N=64 n=1 h=0.4"
#
# Keys: N (total, both layers), n (TOTAL density n r0²; each layer has n/2),
#       h, steps_coarse, steps_fine, steps, equil, n_points (R0 sweep points),
#       r_min, d_shoot, tol_shoot

include(joinpath(@__DIR__, "lib.jl"))
include(joinpath(REPO, "Stage2_Bilayer_Dipolar_Bosons", "src", "wavefunction.jl"))
include(joinpath(REPO, "Stage2_Bilayer_Dipolar_Bosons", "src", "optimization.jl"))

function stage1_Rmatch(N::Int, n::Float64, L::Float64)
    s1 = run_dir("stage1", stage1_vmc_name(N ÷ 2, n / 2))
    path = result_path(s1, "Rmatch_optimum", (N=N ÷ 2, L=L))
    isfile(path) || error("No Stage I R_match at $path — run Stage I VMC with N=$(N÷2), n=$(n/2) first.")
    return load_run(path; run=:last).result.R_opt, s1
end

function main(line::AbstractString)
    p = parse_line(line)
    N      = getnum(p, "N", Int)
    n      = getnum(p, "n", Float64)
    h      = getnum(p, "h", Float64)
    coarse = getnum(p, "steps_coarse", Int; default=10^6)
    fine   = getnum(p, "steps_fine", Int; default=10^6)
    steps  = getnum(p, "steps", Int; default=10^7)
    equil  = getnum(p, "equil", Int; default=200 * N)
    npts   = getnum(p, "n_points", Int; default=16)
    r_min  = getnum(p, "r_min", Float64; default=1e-6)
    Δs     = getnum(p, "d_shoot", Float64; default=1e-4)
    tol    = getnum(p, "tol_shoot", Float64; default=1e-10)
    iseven(N) || error("N must be even (N/2 per layer)")
    L = sqrt(N / n)

    R_match, s1dir = stage1_Rmatch(N, n, L)
    dir = run_dir("stage2", stage2_vmc_name(N, n, h))
    t0 = start_run(dir, line)
    write(joinpath(dir, "stage1_source.txt"), s1dir * "\n")
    println("Stage II VMC: N=$N, n r0²=$n (total), h=$h, L=$L, R_match=$R_match"); flush(stdout)

    Constants = calculate_constants(L, R_match)
    R0_opt, E_opt, err_opt, eb_sweep = optimize_R0(h, R_match, Constants, r_min, Δs, tol,
                                                   L, N, n, npts, coarse, fine, dir)
    fAB = build_fAB(h, R0_opt, r_min, Δs, tol, n, N)
    fAB === nothing && error("build_fAB failed at R0_opt = $R0_opt")
    _, _, itp_u, itp_up, itp_upp, eb_box = fAB
    trial = BilayerTrial(; R_match, Constants, R0=R0_opt, itp_u, itp_up, itp_upp, h)

    result, st, delta = vmc_production(trial, (A=N ÷ 2, B=N ÷ 2), L, steps, equil)
    acc = result.acceptance_ratio
    zmax = estimator_consistency(st)
    z_drift, ok_drift = drift_check(result.energies)

    # Base DMC time step: all-particle moves tuned to 50 % acceptance,
    # Δτ = δ²/(2D). Stored here once so every DMC run of this point scales
    # the same number.
    δ_all, Δτ_tuned, acc_all = tune_delta_dmc(trial, result.coords, L)

    E_tail_per_N = tail_energy(n, N, h)   # AA+BB+AB, per particle
    wall = time() - t0
    save_run(joinpath(dir, "results.jld2"),
             (; N, n, h, L, R_match, R0_opt, steps, equil, coarse, fine, npts, r_min, Δs, tol, delta),
             (; result..., stats=st, acc, zmax, z_drift, E_tail_per_N, eb_box, E_opt_sweep=E_opt,
                err_opt_sweep=err_opt, δ_all, Δτ_tuned, acc_all, wall); overwrite=true)

    write_summary(dir, [
        "stage" => "II", "method" => "VMC", "N" => N, "n_r0sq_total" => n, "h" => h, "L" => L,
        "R_match" => R_match, "R0_opt" => R0_opt,
        "E_per_N" => st.local_.mean / N, "err_per_N" => st.local_.err / N,
        "E_tail_per_N" => E_tail_per_N,
        "E_per_N_plus_tail" => st.local_.mean / N + E_tail_per_N,
        "eps_b_box(psi'(L/2)=0)" => eb_box,
        "E_drift_per_N" => st.drift.mean / N, "E_lap_per_N" => st.lap.mean / N,
        "estimator_max_dev_sigma" => @sprintf("%.2f %s", zmax, flag(zmax <= 3)),
        "acceptance" => @sprintf("%.3f %s", acc, flag(0.4 <= acc <= 0.6)),
        "plateau" => "B=$(st.local_.B) $(flag(st.local_.plateau_found))",
        "tau_int_sweeps" => @sprintf("%.1f", st.local_.tau_int),
        "n_indep" => @sprintf("%.0f %s", st.local_.n_indep, flag(st.local_.n_indep >= 50)),
        "halves_drift_sigma" => @sprintf("%.2f %s", z_drift, flag(ok_drift)),
        "dtau_tuned(all-move 50%)" => Δτ_tuned,
        "wall_s" => round(Int, wall),
    ])
    println("Done in $(round(wall/60, digits=1)) min.")
end

main(only(ARGS))
