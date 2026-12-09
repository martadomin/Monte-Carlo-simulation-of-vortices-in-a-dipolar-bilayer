# benchmarks/stage1_2/eps_b.jl
#
# Free-space dimer binding energy ε_b(h) for the bilayer, from the repo's
# shooting method (find_energy_b) with ψ'(r_max) = 0 at increasing r_max,
# so convergence to the isolated-pair value can be checked. The value used
# in the simulations (r_max = L/2) is box-dependent and too deep once the
# dimer is larger than the box; Macià et al. use the free two-body ε_b.
# Also repeats the largest r_max with half the RK4 step. Usage:
#   julia --project=<repo> -t <threads> eps_b.jl "h=0.2,0.3,0.35,0.4,0.5,0.7,1.0 L=8,7.74597,11.3137 rmax=25,100,400"
# Writes runs/eps_b/eps_b.csv.

include(joinpath(@__DIR__, "lib.jl"))

parse_list(s) = parse.(Float64, split(s, ","))

function main(line::AbstractString)
    p = parse_line(line)
    hs    = parse_list(p["h"])
    Ls    = parse_list(get(p, "L", "8"))
    rmaxs = parse_list(get(p, "rmax", "25,100,400"))
    r_min = getnum(p, "r_min", Float64; default=1e-6)
    Δ0    = getnum(p, "d_shoot", Float64; default=1e-4)
    tol   = getnum(p, "tol_shoot", Float64; default=1e-10)

    dir = run_dir("eps_b", "eps_b")
    isfile(joinpath(dir, "eps_b.csv")) && error("$dir/eps_b.csv exists — move it to recompute.")
    start_run(dir, line)

    # (h, label, r_max, Δ) jobs: box values for each L, then growing r_max,
    # then the largest r_max at half the step.
    jobs = Tuple{Float64,String,Float64,Float64}[]
    for h in hs
        Δ = min(Δ0, h^(3/2) / 20)         # same step rule as build_fAB
        for L in Ls;    push!(jobs, (h, "box_L$(fmtnum(L))", L / 2, Δ)); end
        for r in rmaxs; push!(jobs, (h, "rmax", r, Δ)); end
        push!(jobs, (h, "rmax_halfstep", maximum(rmaxs), Δ / 2))
    end
    eb = Vector{Float64}(undef, length(jobs))
    Threads.@threads :dynamic for i in eachindex(jobs)
        h, _, r, Δ = jobs[i]
        eb[i] = try find_energy_b(r_min, h, r, Δ, tol) catch e; @warn "h=$h r_max=$r failed: $e"; NaN end
    end

    open(joinpath(dir, "eps_b.csv"), "w") do io
        println(io, "h,kind,r_max,step,eps_b")
        for (j, e) in zip(jobs, eb)
            @printf(io, "%g,%s,%g,%g,%.12g\n", j[1], j[2], j[3], j[4], e)
        end
    end
    print(read(joinpath(dir, "eps_b.csv"), String))
end

main(only(ARGS))
