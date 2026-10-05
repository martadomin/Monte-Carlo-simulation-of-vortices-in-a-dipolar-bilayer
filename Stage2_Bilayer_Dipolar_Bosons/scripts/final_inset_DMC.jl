# Stage2_Bilayer_Dipolar_Bosons/scripts/final_inset_DMC.jl
#
# Inset figure: E/N (+ tail) and ε_b/2 vs h/r₀ — DMC only.
# Expects: num_part, nr0_sq, h_vals, stage_dir, stage1_dir

using Plots, LaTeXStrings

h_found, E_corr_vals, err_vals = load_h_sweep_dmc(num_part, nr0_sq, h_vals, stage_dir)
eb = exact_binding_energy_interp(stage_dir, h_vals, L, r_min, Δ_shoot, tol_shoot)
E_single = single_layer_reference(num_part, nr0_sq, stage1_dir)

h_range = collect(LinRange(minimum(h_found), maximum(h_found), 200))

pgfplotsx()
p = scatter(h_found, E_corr_vals; yerror=err_vals, label="DMC",
            xlabel=L"h/r_0", ylabel=L"E/N \, [\hbar^2/(mr_0^2)]",
            marker=:diamond, markersize=8, color=:darkorange, framestyle=:box, legend=:topleft)
plot!(p, h_range, eb.(h_range) ./ 2; label=L"\varepsilon_b/2", linewidth=2, color=:black)
hline!(p, [0.0]; color=:black, linestyle=:dash, label="")
isfinite(E_single) && hline!(p, [E_single]; color=:red, linestyle=:dash,
                              label=L"nr_0^2=%$(nr0_sq/2)\ \mathrm{(single\ layer)}")

mkpath(joinpath(stage_dir, "data", "plots"))
savefig(p, joinpath(stage_dir, "data", "plots", "Inset_DMC_N$(num_part)_nr0sq$(nr0_sq).pdf"))
display(p)