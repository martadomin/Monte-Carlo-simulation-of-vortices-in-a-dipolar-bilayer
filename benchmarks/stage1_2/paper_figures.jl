# Our results drawn in the layout of the two reference figures:
#
#   astrakharchik2007_fig1.png/.pdf  Astrakharchik et al., PRL 98, 060405 (2007), Fig. 1:
#       E/N in units of (hbar^2/m r0^2)(n r0^2)^{3/2} vs n r0^2 with the gas- and
#       solid-phase fits (the paper's solid-phase finite-size inset is omitted:
#       the code simulates only the liquid).
#   macia2014_fig1.png/.pdf  Macia et al., PRA 90, 043623 (2014), Fig. 1:
#       E/N - eps_b/2 vs h/r0 at n r0^2 = 1, with the single-layer limits;
#       inset: E/N and eps_b/2 vs h/r0.
#
#   julia --project=../.. -t <threads> paper_figures.jl [RUNS_DIR]
#
# Runs analysis.jl first (same outputs, same folder). The eps_b(h) curve for the
# inset is computed once with the repo's shooting method (r_max = 100) and cached
# in RUNS_DIR/analysis/eps_b_curve.csv.

include(joinpath(@__DIR__, "analysis.jl"))
include(joinpath(@__DIR__, "lib.jl"))      # find_energy_b

# ------------------------------------------------- reference-figure values ----

# Astrakharchik 2007: E/N = a1 x^{3/2} + a2 x^{5/4} + a3 x^{1/2}
fit_gas(x)   = 4.536 + 4.38 * x^(-1/4) + 1.2 / x
fit_solid(x) = 4.431 + 4.803 * x^(-1/4) + 2.52 / x

# Macia 2014 horizontal lines: single layer at density n/2.
#  - h << r0: dimers (mass 2m, dipole 2d -> r0~ = 8 r0) at n~ r0~^2 = 32; per particle
#    E/N = fit_gas(32) * 32^{3/2} * hbar^2/(2m (8 r0)^2) / 2 = fit_gas(32) / sqrt(2)
#  - h >> r0: independent layers at n r0^2 = 0.5, value read from the figure's
#    dashed line (outside the range of the 2007 fit).
const E_DIMER_LIMIT = fit_gas(32.0) / sqrt(2)
const E_LAYER_LIMIT = 3.6138

# Macia Fig. 1 inset (E/N, red = guiding fn Eq. 2), read from the PDF's vector
# graphics like ref/macia2014_fig1.csv; inset resolution about 0.01.
const MACIA_INSET = [(0.2998, -1.5117), (0.3158, -0.3555), (0.3988, 2.4847), (0.5008, 3.2515),
                     (0.6003, 3.4668), (0.6308, 3.4961), (0.7002, 3.5557), (0.7972, 3.5850),
                     (0.9000, 3.6143), (1.0000, 3.6143)]

# -------------------------------------------------------- eps_b(h) curve ------

function eps_b_curve(path)
    if !isfile(path)
        hs = collect(0.30:0.01:1.30)
        eb = similar(hs)
        Threads.@threads :dynamic for i in eachindex(hs)
            h = hs[i]
            eb[i] = try find_energy_b(1e-6, h, 100.0, min(1e-4, h^(3/2) / 20), 1e-10) catch; NaN end
        end
        open(path, "w") do io
            println(io, "h,eps_b")
            for (h, e) in zip(hs, eb); @printf(io, "%.4f,%.12g\n", h, e); end
        end
    end
    rows = [parse.(Float64, split(l, ',')) for l in Iterators.drop(eachline(path), 1)]
    first.(rows), last.(rows)
end
hc, ebc = eps_b_curve(joinpath(OUT, "eps_b_curve.csv"))

# ============================================== Astrakharchik 2007, Fig. 1 ====

xs_lin = range(20, 1000; length = 400)
pa = plot(xs_lin, fit_gas.(xs_lin); color = :blue, ls = :dashdot, lw = 1.2, label = "liquid (fit, 2007)",
          xlims = (0, 1000), ylims = (5.2, 6.6), xlabel = raw"$n r_0^2$",
          ylabel = raw"$E/N \; / \; (n r_0^2)^{3/2}$  [$\hbar^2/m r_0^2$]",
          legend = :bottomleft, size = (620, 560), left_margin = 3Plots.mm)
plot!(pa, xs_lin, fit_solid.(xs_lin); color = :red, ls = :dashdotdot, lw = 1.2, label = "solid (fit, 2007)")
e1 = sort([e for e in ext if e[:stage] == "I" && e[:what] == "N->inf"]; by = e -> e[:n])
scatter!(pa, [e[:n] for e in e1], [e[:E] for e in e1]; yerror = [e[:err] for e in e1],
         color = :blue, marker = :square, ms = 4, msc = :blue, label = "this work, DMC liquid, N → ∞")
d100 = sort([r for r in rows if r[:stage] == "I" && r[:N] == 100 && !isnan(r[:E_DMC]) &&
             r[:kappa_or_factor] == 4e-3 && r[:Nw] == 200 && r[:tag] == ""]; by = r -> r[:n])
scatter!(pa, [r[:n] for r in d100], [r[:E_DMC] for r in d100]; color = :white, msc = :blue, marker = :square,
         ms = 3.5, label = "this work, DMC liquid, N = 100")

savefig(pa, joinpath(OUT, "astrakharchik2007_fig1.png")); savefig(pa, joinpath(OUT, "astrakharchik2007_fig1.pdf"))

# ==================================================== Macia 2014, Fig. 1 =====

r64 = sort([r for r in rows if r[:stage] == "II" && r[:N] == 64 && r[:tag] == "prod"]; by = r -> r[:h])
ext2 = [e for e in ext if e[:stage] == "II"]
pm = plot(; xlims = (0, 1.5), ylims = (3.5, 4.65), xlabel = raw"$h/r_0$",
          ylabel = raw"$E/N - \epsilon_b/2$  [$\hbar^2/m r_0^2$]", legend = :bottomleft,
          size = (650, 520), left_margin = 3Plots.mm)
plot!(pm, [0.0, 0.5], fill(E_DIMER_LIMIT, 2); color = :black, ls = :dashdot, lw = 1.2,
      label = raw"dimer layer, $\tilde n \tilde r_0^2 = 32$")
plot!(pm, [1.0, 1.5], fill(E_LAYER_LIMIT, 2); color = :black, ls = :dash, lw = 1.2,
      label = raw"single layer, $\tilde n \tilde r_0^2 = 0.5$")
for (ser, lab, fc, mc) in (("jastrow", "Macià 2014, Eq. (2)", "#e07a7a", "#c03030"),
                           ("pair", "Macià 2014, Eq. (3)", :white, "#4060d0"))
    pts = get(refser, ser, NTuple{3,Float64}[])
    scatter!(pm, first.(pts), [p[2] for p in pts]; color = fc, msc = mc, ms = 4.5, label = lab)
end
scatter!(pm, [r[:h] for r in r64], [r[:E_DMC] for r in r64]; yerror = [r[:err_DMC] for r in r64],
         color = :black, marker = :square, ms = 4, msc = :black, label = "this work, DMC, N = 64")
scatter!(pm, [e[:h] for e in ext2], [e[:E] for e in ext2]; yerror = [e[:err] for e in ext2],
         color = :white, msc = :black, marker = :diamond, ms = 5, label = "this work, DMC, N → ∞")

# inset: E/N and eps_b/2 vs h
EN(r) = r[:E_DMC] + eps[r[:h]][1] / 2
plot!(pm, hc, ebc ./ 2; color = :black, lw = 1.2, label = "",
      inset = (1, bbox(0.50, 0.06, 0.46, 0.36)), subplot = 2, xlims = (0, 1.25), ylims = (-2.5, 5),
      xlabel = raw"$h/r_0$", ylabel = raw"$E/N$", guidefontsize = 8, tickfontsize = 7, framestyle = :box)
hline!(pm, [0.0]; subplot = 2, color = :gray, lw = 0.5, label = "")
hline!(pm, [E_LAYER_LIMIT]; subplot = 2, color = :black, ls = :dash, label = "")
scatter!(pm, first.(MACIA_INSET), last.(MACIA_INSET); subplot = 2, color = "#e07a7a", msc = "#c03030",
         ms = 3.5, label = "")
scatter!(pm, [r[:h] for r in r64], EN.(r64); subplot = 2, color = :black, marker = :square, ms = 3, label = "")
annotate!(pm, 0.62, -1.4, text(raw"$\epsilon_b/2$", 8); subplot = 2)
savefig(pm, joinpath(OUT, "macia2014_fig1.png")); savefig(pm, joinpath(OUT, "macia2014_fig1.pdf"))

@printf("\ndimer-layer limit %.4f, single-layer limit %.4f (from the figure)\n", E_DIMER_LIMIT, E_LAYER_LIMIT)
println("paper-style figures written to $OUT")
