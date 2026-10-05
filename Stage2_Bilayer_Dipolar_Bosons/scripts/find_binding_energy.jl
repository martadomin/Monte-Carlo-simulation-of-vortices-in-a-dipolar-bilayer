# Stage2_Bilayer_Dipolar_Bosons/scripts/find_binding_energy.jl
#
# Builds (or loads from cache) the dimer binding energy table ε_b(h) used
# by the Fig1/inset plots — see exact_binding_energy_interp.
# Expects: h_vals, r_min, Δ_shoot, tol_shoot, L, stage_dir

eb = exact_binding_energy_interp(stage_dir, h_vals, L, r_min, Δ_shoot, tol_shoot)
for h in h_vals
    println("h = $(round(h, digits=4)) → ε_b = $(round(eb(h), digits=6))")
end
