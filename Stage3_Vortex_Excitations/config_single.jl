# Stage3_Vortex_Excitations/config_single.jl
#
# Single layer, one centred vortex: log law of E_v(N) = E(l) - E(0).

nr0_sq = 1.0
# (N, l) points. l = 0 is needed at every N; a slope needs at least two sizes per l.
points = [(N, l) for N in (16, 36, 64, 100, 144) for l in (0, 1)]
append!(points, [(36, 2), (100, 2)])

Δτ_vals      = [0.01, 0.005, 0.0025]   # linear DMC, extrapolated linearly to Δτ = 0
num_walkers  = 400
τ_equil      = 10.0                    # imaginary time, same for every Δτ
τ_prod       = 100.0
τ_obs        = 0.1                     # interval between observable samples
num_bins     = 100
num_steps_Rmatch = 2*10^5              # VMC moves per R_match point, if not optimized yet

stage_dir  = @__DIR__
stage1_dir = joinpath(@__DIR__, "..", "Stage1_2D_Dipol_System")
