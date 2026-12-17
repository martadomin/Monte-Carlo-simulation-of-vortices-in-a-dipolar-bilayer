# Analysis of the Stage I / Stage II benchmark runs.
#
#   julia --project=../.. analysis.jl [RUNS_DIR]
#
# Reads every runs/{stage1,stage2}/*/summary.txt plus runs/eps_b/eps_b/eps_b.csv
# and writes to RUNS_DIR/analysis/:
#   points.csv            one row per run: parameters, E_VMC, E_DMC, errors,
#                         reference, deviation in sigma and in %, flags
#   extrapolations.csv    N -> infinity (E_N = E_inf + C/sqrt(N)) and 1/Nw -> 0
#   reproducibility.csv   new code vs old code (Phase R, N=30 / N=60)
#   stage1.png/.pdf       E/(N n^{3/2}) vs n r0^2 over the Astrakharchik fit,
#                         with residual panel (E - E_fit)/E_fit
#   stage2.png/.pdf       E/N - eps_b/2 vs h (VMC, DMC)
#
# Stage II reference points: ref/macia2014_fig1.csv (columns series,h,E,err;
# E = E/N - eps_b/2 in hbar^2/(m r0^2), digitized from Macia et al. PRA 90,
# 043623 (2014), Fig. 1). The "jastrow" series (red, guiding function Eq. 2,
# the same form as ours) is the reference, linearly interpolated in h where the
# paper has no point at our h; the "pair" series (blue, Eq. 3) is reported
# alongside. The paper's points are extrapolated to N -> infinity.
#
# Quantities compared:
#   Stage I : E/(N n^{3/2}) including the tail, vs the fit of Astrakharchik et al.
#             PRL 98, 060405 (2007):  4.536 + 4.38 x^{-1/4} + 1.2 x^{-1},  x = n r0^2
#             (gas phase; a1 = 4.536(8), a2 = 4.38(4), a3 = 1.2(3), whose errors are
#             propagated into the reference error used in the sigma test)
#   Stage II: E/N (with tail) - eps_b/2, eps_b = free-space dimer energy.
# A point is flagged when it deviates from its reference by > 3 sigma or > 1 %.

using Printf, Statistics, Plots
gr()

const HERE = @__DIR__
const RUNS = length(ARGS) >= 1 ? abspath(ARGS[1]) : get(ENV, "BENCH_RUNS", joinpath(HERE, "runs"))
const OUT  = joinpath(RUNS, "analysis")
const REFFILE = joinpath(HERE, "ref", "macia2014_fig1.csv")
mkpath(OUT)

# ---------------------------------------------------------------- input ------

"Parse `key = value` lines of a summary.txt (values kept as strings)."
function read_summary(path)
    d = Dict{String,String}()
    for line in eachline(path)
        m = match(r"^(\S+)\s+=\s+(.*)$", line)
        m === nothing || (d[m[1]] = strip(m[2]))
    end
    d
end

num(d, k) = haskey(d, k) ? parse(Float64, first(split(d[k]))) : NaN
runflags(d) = join(sort([k for (k, v) in d if occursin("FLAG", v)]), ";")

"Tag of a run = suffix of its folder name after the standard fields (e.g. prod, dtcheck)."
function dir_tag(name)
    m = match(r"_(prod|dtcheck)$", name)
    m === nothing ? "" : m[1]
end

load(stage) = [(name = n, s = read_summary(joinpath(RUNS, stage, n, "summary.txt")))
               for n in sort(readdir(joinpath(RUNS, stage)))
               if isfile(joinpath(RUNS, stage, n, "summary.txt"))]

"""
Free-space dimer energy for each h from eps_b.csv: the `rmax` row with the
largest r_max whose value has not collapsed to ~1e-11 (the shooting method
underflows at large r_max for tightly bound dimers); if every rmax row
collapsed, the largest-box value (box size irrelevant for a tight dimer).
"""
function eps_b_table(path)
    rows = [split(l, ',') for l in Iterators.drop(eachline(path), 1) if !isempty(strip(l))]
    tab = Dict{Float64,Tuple{Float64,String}}()
    for h in unique(parse(Float64, r[1]) for r in rows)
        rs = [r for r in rows if parse(Float64, r[1]) == h]
        ok(r) = parse(Float64, r[5]) < -1e-6
        free = [r for r in rs if r[2] == "rmax" && ok(r)]
        if !isempty(free)
            r = free[argmax([parse(Float64, r[3]) for r in free])]
            tab[h] = (parse(Float64, r[5]), "rmax=" * r[3])
        else
            box = [r for r in rs if startswith(r[2], "box") && ok(r)]
            r = box[argmax([parse(Float64, r[3]) for r in box])]
            tab[h] = (parse(Float64, r[5]), r[2] * "(all rmax collapsed)")
        end
    end
    tab
end

# --------------------------------------------------------------- physics -----

fit_astrakharchik(x) = 4.536 + 4.38 * x^(-1/4) + 1.2 / x

"""
Uncertainty of the fit from the published coefficient errors a1 = 4.536(8),
a2 = 4.38(4), a3 = 1.2(3), propagated as if uncorrelated (the covariance is not
published; the coefficients of such a fit are usually anti-correlated, so this
is likely an overestimate).
"""
fit_err(x) = sqrt(0.008^2 + (0.04 * x^(-1/4))^2 + (0.3 / x)^2)

"""
Weighted least squares of y = a + b x; returns a, b, err(a), chi2/dof (NaN if
dof = 0). When chi2/dof > 1 the error of a is scaled by sqrt(chi2/dof) (Birge
ratio), so a model that does not describe the points within their errors does
not give an over-precise intercept.
"""
function wls(x, y, s)
    w = 1 ./ s .^ 2
    S, Sx, Sy, Sxx, Sxy = sum(w), sum(w .* x), sum(w .* y), sum(w .* x .^ 2), sum(w .* x .* y)
    Δ = S * Sxx - Sx^2
    a = (Sxx * Sy - Sx * Sxy) / Δ
    b = (S * Sxy - Sx * Sy) / Δ
    ea = sqrt(Sxx / Δ)
    dof = length(x) - 2
    chi2 = dof > 0 ? sum(w .* (y .- a .- b .* x) .^ 2) / dof : NaN
    dof > 0 && chi2 > 1 && (ea *= sqrt(chi2))
    a, b, ea, chi2
end

# ------------------------------------------------------------- tables --------

const COLS = [:stage, :method_pair, :N, :n, :h, :dtau, :kappa_or_factor, :Nw, :tag,
              :quantity, :E_VMC, :err_VMC, :E_DMC, :err_DMC, :E_ref, :E_ref_err, :ref_source, :E_ref_pair, :dev_DMC_pair_pct,
              :dev_DMC_sigma, :dev_DMC_pct, :dev_VMC_pct, :flag, :run_flags, :run]

fmt(x::Real) = isnan(x) ? "" : (isinteger(x) && abs(x) < 1e6 ? string(Int(x)) : @sprintf("%.8g", x))
fmt(x) = replace(string(x), ',' => ';')

function write_csv(path, rows, cols)
    open(path, "w") do io
        println(io, join(cols, ','))
        for r in rows
            println(io, join((fmt(get(r, c, "")) for c in cols), ','))
        end
    end
end

function flag_of(dev_sigma, dev_pct)
    f = String[]
    !isnan(dev_sigma) && abs(dev_sigma) > 3 && push!(f, ">3sigma")
    !isnan(dev_pct) && abs(dev_pct) > 1 && push!(f, ">1%")
    join(f, ";")
end

rows = Dict{Symbol,Any}[]

# ---- Stage I
s1 = load("stage1")
vmc1 = Dict((Int(num(r.s, "N")), num(r.s, "n_r0sq")) => r for r in s1 if r.s["method"] == "VMC")
dmc1 = [r for r in s1 if startswith(r.s["method"], "DMC")]
used_vmc = Set{Tuple{Int,Float64}}()

for r in dmc1
    N, n = Int(num(r.s, "N")), num(r.s, "n_r0sq")
    v = get(vmc1, (N, n), nothing)
    v === nothing || push!(used_vmc, (N, n))
    ref = fit_astrakharchik(n)
    E, e = num(r.s, "E_over_n32_plus_tail"), num(r.s, "err_over_n32")
    EV = v === nothing ? NaN : num(v.s, "E_over_n32_plus_tail")
    dσ, dp = (E - ref) / hypot(e, fit_err(n)), 100 * (E - ref) / ref
    push!(rows, Dict(:stage => "I", :method_pair => v === nothing ? "DMC" : "VMC+DMC",
        :N => N, :n => n, :h => NaN, :dtau => num(r.s, "dtau"),
        :kappa_or_factor => num(r.s, "kappa"), :Nw => num(r.s, "Nw_target"), :tag => dir_tag(r.name),
        :quantity => "E/(N n^1.5)+tail", :E_VMC => EV,
        :err_VMC => v === nothing ? NaN : num(v.s, "err_over_n32"),
        :E_DMC => E, :err_DMC => e, :E_ref => ref, :E_ref_err => fit_err(n), :ref_source => "Astrakharchik2007 fit",
        :dev_DMC_sigma => dσ, :dev_DMC_pct => dp, :dev_VMC_pct => 100 * (EV - ref) / ref,
        :flag => flag_of(dσ, dp),
        :run_flags => join(filter(!isempty, [runflags(r.s), v === nothing ? "" : "VMC:" * runflags(v.s)]), ";"),
        :run => r.name))
end
for ((N, n), v) in sort(collect(vmc1); by = first)
    (N, n) in used_vmc && continue
    ref = fit_astrakharchik(n)
    EV = num(v.s, "E_over_n32_plus_tail")
    push!(rows, Dict(:stage => "I", :method_pair => "VMC", :N => N, :n => n, :h => NaN,
        :dtau => NaN, :kappa_or_factor => NaN, :Nw => NaN, :tag => "",
        :quantity => "E/(N n^1.5)+tail", :E_VMC => EV, :err_VMC => num(v.s, "err_over_n32"),
        :E_DMC => NaN, :err_DMC => NaN, :E_ref => ref, :E_ref_err => fit_err(n), :ref_source => "Astrakharchik2007 fit",
        :dev_DMC_sigma => NaN, :dev_DMC_pct => NaN, :dev_VMC_pct => 100 * (EV - ref) / ref,
        :flag => "", :run_flags => runflags(v.s), :run => v.name))
end

# ---- Stage II
eps = eps_b_table(joinpath(RUNS, "eps_b", "eps_b", "eps_b.csv"))
# series => sorted [(h, E, err)], series = "jastrow" (Eq. 2, red) or "pair" (Eq. 3, blue)
refser = Dict{String,Vector{NTuple{3,Float64}}}()
if isfile(REFFILE)
    for l in eachline(REFFILE)
        (isempty(strip(l)) || startswith(l, '#') || startswith(l, "series")) && continue
        f = split(l, ',')
        push!(get!(refser, f[1], NTuple{3,Float64}[]), (parse(Float64, f[2]), parse(Float64, f[3]), parse(Float64, f[4])))
    end
    foreach(sort!, values(refser))
end
const refpts = !isempty(refser)

"""
Monotone cubic (Fritsch-Carlson) interpolation of y(x) at xq; x sorted.
"""
function pchip(x, y, xq)
    n = length(x)
    d = diff(y) ./ diff(x)
    m = similar(y)
    m[1], m[n] = d[1], d[n-1]
    for k in 2:n-1
        m[k] = d[k-1] * d[k] <= 0 ? 0.0 : (d[k-1] + d[k]) / 2
    end
    for k in 1:n-1
        if d[k] == 0
            m[k] = m[k+1] = 0.0
        else
            a, b = m[k] / d[k], m[k+1] / d[k]
            r = a^2 + b^2
            r > 9 && (m[k] = 3a / sqrt(r) * d[k]; m[k+1] = 3b / sqrt(r) * d[k])
        end
    end
    k = clamp(searchsortedlast(x, xq), 1, n - 1)
    hk = x[k+1] - x[k]; t = (xq - x[k]) / hk
    h00, h10, h01, h11 = 2t^3 - 3t^2 + 1, t^3 - 2t^2 + t, -2t^3 + 3t^2, t^3 - t^2
    h00 * y[k] + h10 * hk * m[k] + h01 * y[k+1] + h11 * hk * m[k+1]
end

"""
Reference value of `series` at h: monotone cubic interpolation in log10(h)
through the digitized points (the red series is on a uniform log10 h grid);
(NaN, 0, "") outside the digitized range. The source names the bracketing points.
"""
function ref_at(series, h)
    pts = get(refser, series, NTuple{3,Float64}[])
    (isempty(pts) || !(pts[1][1] - 1e-3 <= h <= pts[end][1] + 1e-3)) && return (NaN, 0.0, "")
    xs, ys = log10.(first.(pts)), [p[2] for p in pts]
    hq = clamp(h, pts[1][1], pts[end][1])
    k = clamp(searchsortedlast(first.(pts), hq), 1, length(pts) - 1)
    src = abs(pts[k][1] - h) < 1e-3 ? @sprintf("Macia2014 Fig1 %s h=%.4f", series, pts[k][1]) :
          abs(pts[k+1][1] - h) < 1e-3 ? @sprintf("Macia2014 Fig1 %s h=%.4f", series, pts[k+1][1]) :
          @sprintf("Macia2014 Fig1 %s pchip %.4f-%.4f", series, pts[k][1], pts[k+1][1])
    (pchip(xs, ys, log10(hq)), max(pts[k][3], pts[k+1][3]), src)
end

s2 = load("stage2")
vmc2 = Dict((Int(num(r.s, "N")), num(r.s, "h")) => r for r in s2 if r.s["method"] == "VMC")
dmc2 = [r for r in s2 if startswith(r.s["method"], "DMC")]
used_vmc2 = Set{Tuple{Int,Float64}}()
shift(h) = haskey(eps, h) ? eps[h][1] / 2 : NaN

for r in dmc2
    N, h = Int(num(r.s, "N")), num(r.s, "h")
    v = get(vmc2, (N, h), nothing)
    v === nothing || push!(used_vmc2, (N, h))
    E = num(r.s, "E_per_N_plus_tail") - shift(h)
    e = num(r.s, "err_per_N")
    EV = v === nothing ? NaN : num(v.s, "E_per_N_plus_tail") - shift(h)
    ref, eref, rsrc = ref_at("jastrow", h)
    dσ = (E - ref) / sqrt(e^2 + eref^2)
    dp = 100 * (E - ref) / abs(ref)
    push!(rows, Dict(:stage => "II", :method_pair => v === nothing ? "DMC" : "VMC+DMC",
        :N => N, :n => num(r.s, "n_r0sq_total"), :h => h, :dtau => num(r.s, "dtau"),
        :kappa_or_factor => num(r.s, "dtau") / num(r.s, "dtau_tuned"),
        :Nw => num(r.s, "Nw_target"), :tag => dir_tag(r.name),
        :quantity => "E/N+tail-eps_b/2", :E_VMC => EV,
        :err_VMC => v === nothing ? NaN : num(v.s, "err_per_N"),
        :E_DMC => E, :err_DMC => e, :E_ref => ref, :E_ref_err => eref, :ref_source => rsrc,
        :E_ref_pair => ref_at("pair", h)[1], :dev_DMC_pair_pct => 100 * (E - ref_at("pair", h)[1]) / abs(ref_at("pair", h)[1]),
        :dev_DMC_sigma => dσ, :dev_DMC_pct => dp, :dev_VMC_pct => 100 * (EV - ref) / abs(ref),
        :flag => flag_of(dσ, dp),
        :run_flags => join(filter(!isempty, [runflags(r.s), v === nothing ? "" : "VMC:" * runflags(v.s)]), ";"),
        :run => r.name))
end
for ((N, h), v) in sort(collect(vmc2); by = first)
    (N, h) in used_vmc2 && continue
    EV = num(v.s, "E_per_N_plus_tail") - shift(h)
    push!(rows, Dict(:stage => "II", :method_pair => "VMC", :N => N, :n => num(v.s, "n_r0sq_total"),
        :h => h, :dtau => NaN, :kappa_or_factor => NaN, :Nw => NaN, :tag => "",
        :quantity => "E/N+tail-eps_b/2", :E_VMC => EV, :err_VMC => num(v.s, "err_per_N"),
        :E_DMC => NaN, :err_DMC => NaN, :E_ref => NaN, :ref_source => "",
        :dev_DMC_sigma => NaN, :dev_DMC_pct => NaN, :dev_VMC_pct => NaN,
        :flag => "", :run_flags => runflags(v.s), :run => v.name))
end

sort!(rows; by = r -> (r[:stage], isnan(r[:h]) ? 0.0 : r[:h], r[:n], r[:N],
                        r[:kappa_or_factor] isa Real && !isnan(r[:kappa_or_factor]) ? r[:kappa_or_factor] : 0.0,
                        r[:Nw] isa Real && !isnan(r[:Nw]) ? r[:Nw] : 0.0, r[:tag]))
write_csv(joinpath(OUT, "points.csv"), rows, COLS)

# ---- Extrapolations
ext = Dict{Symbol,Any}[]
# Stage I, N -> inf at kappa = 4e-3, Nw = 200 (production set)
prod1 = [r for r in rows if r[:stage] == "I" && !isnan(r[:E_DMC]) &&
         r[:kappa_or_factor] == 4e-3 && r[:Nw] == 200 && r[:tag] == ""]
for n in sort(unique(r[:n] for r in prod1))
    ps = sort([r for r in prod1 if r[:n] == n]; by = r -> r[:N])
    length(ps) < 2 && continue
    Ns = [r[:N] for r in ps]
    a, b, ea, chi2 = wls(1 ./ sqrt.(Ns), [r[:E_DMC] for r in ps], [r[:err_DMC] for r in ps])
    ref, eref = fit_astrakharchik(n), fit_err(n)
    push!(ext, Dict(:stage => "I", :what => "N->inf", :n => n, :h => NaN, :inputs => "N=" * join(Ns, "/"),
        :E => a, :err => ea, :slope => b, :chi2_dof => chi2, :E_ref => ref,
        :E_ref_err => eref, :dev_sigma => (a - ref) / hypot(ea, eref), :dev_pct => 100 * (a - ref) / ref,
        :flag => flag_of((a - ref) / hypot(ea, eref), 100 * (a - ref) / ref)))
end
# Stage I, 1/Nw -> 0 at n=256, N=100, kappa=4e-3
pw = sort([r for r in rows if r[:stage] == "I" && r[:n] == 256 && r[:N] == 100 &&
           r[:kappa_or_factor] == 4e-3 && !isnan(r[:E_DMC])]; by = r -> r[:Nw])
length(pw) >= 2 && let
    a, b, ea, chi2 = wls(1 ./ [r[:Nw] for r in pw], [r[:E_DMC] for r in pw], [r[:err_DMC] for r in pw])
    ref, eref = fit_astrakharchik(256.0), fit_err(256.0)
    push!(ext, Dict(:stage => "I", :what => "1/Nw->0 (N=100)", :n => 256.0, :h => NaN,
        :inputs => "Nw=" * join(Int.([r[:Nw] for r in pw]), "/"),
        :E => a, :err => ea, :slope => b, :chi2_dof => chi2, :E_ref => ref,
        :E_ref_err => eref, :dev_sigma => (a - ref) / hypot(ea, eref), :dev_pct => 100 * (a - ref) / ref,
        :flag => flag_of((a - ref) / hypot(ea, eref), 100 * (a - ref) / ref)))
end
# Stage II, N -> inf from the production runs at equal dtau
prod2 = [r for r in rows if r[:stage] == "II" && r[:tag] == "prod"]
for h in sort(unique(r[:h] for r in prod2))
    ps = [r for r in prod2 if r[:h] == h]
    length(unique(r[:dtau] for r in ps)) == 1 || continue
    ps = sort(ps; by = r -> r[:N])
    length(ps) < 2 && continue
    Ns = [r[:N] for r in ps]
    a, b, ea, chi2 = wls(1 ./ sqrt.(Ns), [r[:E_DMC] for r in ps], [r[:err_DMC] for r in ps])
    ref, eref, _ = ref_at("jastrow", h)
    push!(ext, Dict(:stage => "II", :what => "N->inf", :n => 1.0, :h => h, :inputs => "N=" * join(Ns, "/"),
        :E => a, :err => ea, :slope => b, :chi2_dof => chi2, :E_ref => ref, :E_ref_err => eref,
        :dev_sigma => (a - ref) / hypot(ea, eref), :dev_pct => 100 * (a - ref) / abs(ref),
        :flag => flag_of((a - ref) / hypot(ea, eref), 100 * (a - ref) / abs(ref))))
end
write_csv(joinpath(OUT, "extrapolations.csv"), ext,
          [:stage, :what, :n, :h, :inputs, :E, :err, :slope, :chi2_dof, :E_ref, :E_ref_err, :dev_sigma, :dev_pct, :flag])

# ---- Reproducibility vs the old code (per-N energies, no tail; old values
# from the old code's own result files, extracted for Phase R)
old = [("I", "VMC", 30, 0.5, NaN, 3.21703, 0.00063, "VMC_N30_n0.5"),
       ("I", "VMC", 30, 32.0, NaN, 958.815, 0.059, "VMC_N30_n32"),
       ("I", "VMC", 30, 64.0, NaN, 2555.64, 0.15, "VMC_N30_n64"),
       ("I", "DMC", 30, 32.0, NaN, 947.092, 0.019, "DMC_N30_n32_k0.001568_Nw400"),
       ("I", "DMC", 30, 64.0, NaN, 2520.235, 0.038, "DMC_N30_n64_k0.001024_Nw400"),
       ("II", "VMC", 60, 1.0, 0.4, 1.9520, 0.0032, "VMC_N60_n1_h0.4"),
       ("II", "DMC", 60, 1.0, 0.4, 1.6689, 0.0025, "DMC_N60_n1_h0.4_dt0.000176373_Nw500")]
repro = Dict{Symbol,Any}[]
for (st, m, N, n, h, Eo, eo, dir) in old
    p = joinpath(RUNS, st == "I" ? "stage1" : "stage2", dir, "summary.txt")
    isfile(p) || continue
    s = read_summary(p)
    E, e = num(s, "E_per_N"), num(s, "err_per_N")
    d = (E - Eo) / sqrt(e^2 + eo^2)
    push!(repro, Dict(:stage => st, :method => m, :N => N, :n => n, :h => h, :E_new => E, :err_new => e,
        :E_old => Eo, :err_old => eo, :diff_sigma => d, :diff_pct => 100 * (E - Eo) / abs(Eo),
        :flag => flag_of(d, NaN), :run_flags => runflags(s), :run => dir))
end
write_csv(joinpath(OUT, "reproducibility.csv"), repro,
          [:stage, :method, :N, :n, :h, :E_new, :err_new, :E_old, :err_old, :diff_sigma, :diff_pct, :flag, :run_flags, :run])

# ------------------------------------------------------------- plots ---------

default(framestyle = :box, grid = false, legendfontsize = 8,
        guidefontsize = 11, tickfontsize = 9, dpi = 200)
const C_VMC, C_DMC, C_EXT, C_REF = "#2a6fdb", "#d1495b", "#222222", "#777777"

# ---- Stage I
xs = exp.(range(log(20), log(400); length = 200))
d1 = [r for r in rows if r[:stage] == "I" && r[:n] >= 16]
v100 = sort([r for r in d1 if r[:N] == 100 && !isnan(r[:E_VMC]) &&
             (r[:method_pair] == "VMC" || (r[:kappa_or_factor] == 4e-3 && r[:Nw] == 200 && r[:tag] == ""))];
            by = r -> r[:n])
p1 = plot(xs, fit_astrakharchik.(xs) .+ fit_err.(xs); fillrange = fit_astrakharchik.(xs) .- fit_err.(xs),
          xscale = :log10, lw = 0, color = C_REF, fillalpha = 0.15, label = "")
plot!(p1, xs, fit_astrakharchik.(xs); color = C_REF, lw = 1.5,
          label = "Astrakharchik et al. (2007) fit ± coeff. errors", ylabel = raw"$E/(N n^{3/2})$  [$\hbar^2 r_0/m$]",
          xticks = ([32, 64, 128, 256], ["32", "64", "128", "256"]), xformatter = _ -> "",
          xlims = (22, 380), legend = :bottomleft)
scatter!(p1, [r[:n] for r in v100] .* 0.97, [r[:E_VMC] for r in v100]; yerror = [r[:err_VMC] for r in v100],
         color = C_VMC, ms = 4, msc = C_VMC, label = "VMC, N = 100")
dm100 = [r for r in v100 if !isnan(r[:E_DMC])]
scatter!(p1, [r[:n] for r in dm100], [r[:E_DMC] for r in dm100]; yerror = [r[:err_DMC] for r in dm100],
         color = C_DMC, ms = 4, msc = C_DMC, label = "DMC, N = 100")
e1 = [e for e in ext if e[:stage] == "I" && e[:what] == "N->inf"]
scatter!(p1, [e[:n] for e in e1] .* 1.03, [e[:E] for e in e1]; yerror = [e[:err] for e in e1],
         color = :white, msc = C_EXT, marker = :diamond, ms = 5, label = "DMC, N \u2192 \u221e")

# residuals: all production DMC points, by N
p1r = hline([0.0]; color = C_REF, lw = 1, label = "", xscale = :log10,
            xticks = ([32, 64, 128, 256], ["32", "64", "128", "256"]), xlims = (22, 380),
            xlabel = raw"$n r_0^2$", ylabel = raw"$(E - E_{fit})/E_{fit}$  [%]", ylims = (-1.15, 1.15), legend = :topright)
plot!(p1r, xs, 100 .* fit_err.(xs) ./ fit_astrakharchik.(xs);
      fillrange = -100 .* fit_err.(xs) ./ fit_astrakharchik.(xs), lw = 0, color = C_REF, fillalpha = 0.15,
      label = "fit uncertainty")
hline!(p1r, [-1.0, 1.0]; color = C_REF, ls = :dot, lw = 1, label = "±1 %")
shapes = Dict(30 => :utriangle, 50 => :circle, 100 => :square, 200 => :dtriangle)
offs = Dict(30 => 0.94, 50 => 0.97, 100 => 1.0, 200 => 1.03)
for N in sort(unique(r[:N] for r in d1 if !isnan(r[:E_DMC])))
    rs = [r for r in d1 if r[:N] == N && !isnan(r[:E_DMC]) &&
          (N == 30 || (r[:kappa_or_factor] == 4e-3 && r[:Nw] == 200 && r[:tag] == ""))]
    isempty(rs) && continue
    scatter!(p1r, [r[:n] for r in rs] .* offs[N], [r[:dev_DMC_pct] for r in rs];
             yerror = [100 * r[:err_DMC] / r[:E_ref] for r in rs], marker = shapes[N],
             color = C_DMC, msc = C_DMC, ms = 4, alpha = N == 100 ? 1.0 : 0.6,
             label = "DMC, N = $N" * (N == 30 ? " (Phase R, small κ)" : ""))
end
scatter!(p1r, [e[:n] for e in e1] .* 1.06, [e[:dev_pct] for e in e1]; yerror = [100 * e[:err] / e[:E_ref] for e in e1],
         color = :white, msc = C_EXT, marker = :diamond, ms = 5, label = "DMC, N \u2192 \u221e")
fig1 = plot(p1, p1r; layout = grid(2, 1; heights = [0.62, 0.38]), size = (650, 700), link = :x,
            left_margin = 4Plots.mm)
savefig(fig1, joinpath(OUT, "stage1.png")); savefig(fig1, joinpath(OUT, "stage1.pdf"))

# ---- Stage II
r2 = sort([r for r in rows if r[:stage] == "II" && r[:N] == 64 && r[:h] >= 0.3 &&
           (r[:tag] == "prod" || r[:method_pair] == "VMC")]; by = r -> r[:h])
p2 = plot(; xlabel = raw"$h/r_0$", ylabel = raw"$E/N - \epsilon_b/2$  [$\hbar^2/(m r_0^2)$]", legend = :topright, size = (650, 450),
          left_margin = 4Plots.mm, bottom_margin = 3Plots.mm)
if refpts
    for (ser, lab, fc) in (("jastrow", "Macià et al. (2014), guiding fn Eq. (2)", C_REF),
                           ("pair", "Macià et al. (2014), guiding fn Eq. (3)", :white))
        pts = get(refser, ser, NTuple{3,Float64}[])
        isempty(pts) && continue
        scatter!(p2, first.(pts), [p[2] for p in pts]; color = fc, msc = C_REF, marker = :circle, ms = 4.5,
                 label = lab)
    end
    plot!(p2; xlims = (0.05, 1.32))
end
plot!(p2, [r[:h] for r in r2], [r[:E_VMC] for r in r2]; yerror = [r[:err_VMC] for r in r2],
      color = C_VMC, marker = :circle, ms = 4, msc = C_VMC, lw = 1, ls = :dash, label = "VMC, N = 64")
rd = [r for r in r2 if !isnan(r[:E_DMC])]
plot!(p2, [r[:h] for r in rd], [r[:E_DMC] for r in rd]; yerror = [r[:err_DMC] for r in rd],
      color = C_DMC, marker = :square, ms = 4, msc = C_DMC, lw = 1, label = "DMC, N = 64")
r128 = [r for r in rows if r[:stage] == "II" && r[:N] == 128 && !isnan(r[:E_DMC])]
scatter!(p2, [r[:h] for r in r128] .+ 0.01, [r[:E_DMC] for r in r128]; yerror = [r[:err_DMC] for r in r128],
         color = C_DMC, marker = :utriangle, ms = 5, msc = C_DMC, label = "DMC, N = 128")
e2 = [e for e in ext if e[:stage] == "II"]
scatter!(p2, [e[:h] for e in e2] .+ 0.02, [e[:E] for e in e2]; yerror = [e[:err] for e in e2],
         color = :white, msc = C_EXT, marker = :diamond, ms = 5, label = "DMC, N \u2192 \u221e (64/128)")
savefig(p2, joinpath(OUT, "stage2.png")); savefig(p2, joinpath(OUT, "stage2.pdf"))

# ------------------------------------------------------------- report --------

println("eps_b used (free space):")
for h in sort(collect(keys(eps)))
    @printf("  h = %-5g  eps_b = %-14.8g  [%s]\n", h, eps[h]...)
end
println("\nflagged points (>3 sigma or >1 % from the reference):")
for r in rows
    isempty(r[:flag]) && continue
    @printf("  %-3s N=%-4d n=%-6g h=%-5s  E_DMC=%.6f(%.6f)  ref=%.6f  %+6.1f sigma  %+6.3f %%  %s\n",
            r[:stage], r[:N], r[:n], isnan(r[:h]) ? "-" : string(r[:h]), r[:E_DMC], r[:err_DMC],
            r[:E_ref], r[:dev_DMC_sigma], r[:dev_DMC_pct], r[:run])
end
println("\nextrapolations:")
for e in ext
    @printf("  %-3s %-16s n=%-5g h=%-5s %-12s E=%.6f(%.6f)  ref=%s  %s\n", e[:stage], e[:what], e[:n],
            isnan(e[:h]) ? "-" : string(e[:h]), e[:inputs], e[:E], e[:err],
            isnan(e[:E_ref]) ? "-" : @sprintf("%.5f (%+.2f sigma, %+.3f %%)", e[:E_ref], e[:dev_sigma], e[:dev_pct]),
            e[:flag])
end
println("\nreproducibility vs old code:")
for r in repro
    @printf("  %-3s %s N=%-3d n=%-5g  new %.6g(%.2g)  old %.6g(%.2g)  %+5.2f sigma  %s\n", r[:stage], r[:method],
            r[:N], r[:n], r[:E_new], r[:err_new], r[:E_old], r[:err_old], r[:diff_sigma], r[:run_flags])
end
refpts || println("\nNo Stage II reference file ($REFFILE): Stage II plotted without paper points.")
println("\nwritten to $OUT")
