# Stage2_Bilayer_Dipolar_Bosons/scripts/optimize_R0.jl
#
# Expects from main_VMC.jl: num_part, nr0_sq, h, L, r_min, Δ_shoot, tol_shoot,
# n_points_sweep, num_steps_coarse, num_steps_fine, stage_dir, stage1_dir

N_half = num_part ÷ 2
R_match = load_Rmatch(stage1_dir, N_half, L)
Constants = calculate_constants(L, R_match)
println("Loaded R_match = $R_match from Stage1 (N_half=$N_half, L=$L)")


R0_opt, E_opt, err_opt, energy_b_opt = optimize_R0(h, R_match, Constants, r_min, Δ_shoot, tol_shoot,
                                                   L, num_part, nr0_sq, n_points_sweep,
                                                   num_steps_coarse, num_steps_fine, stage_dir)
println("R0 set to R0_opt = $R0_opt")
