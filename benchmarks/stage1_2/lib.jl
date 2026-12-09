# benchmarks/stage1_2/lib.jl
#
# Shared helpers for the Stage I/II benchmark drivers: parameter-line
# parsing, per-run output folders with provenance, and the convergence
# diagnostics (blocking with a plateau flag, τ_int, equilibration and
# walker-population checks). Physics lives in the repo's own code; this
# file only glues it together for one-run-per-array-task jobs.

const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const RUNS_ROOT = get(ENV, "BENCH_RUNS", joinpath(@__DIR__, "runs"))

include(joinpath(REPO, "common", "src", "CommonCore.jl"))
using Dates, Printf, Statistics, JLD2

# ── parameters ──────────────────────────────────────────────────────────

"""
    parse_line(line) -> Dict{String,String}

`key=value` pairs separated by whitespace, e.g. "N=50 n=32 steps=1e5".
"""
function parse_line(line::AbstractString)
    d = Dict{String,String}()
    for tok in split(strip(line))
        k, v = split(tok, "="; limit=2)
        d[k] = v
    end
    return d
end

function getnum(p::Dict, key::String, ::Type{T}; default=nothing) where {T<:Real}
    if !haskey(p, key)
        default === nothing && error("Missing parameter '$key' in parameter line")
        return T(default)
    end
    v = tryparse(Float64, p[key])
    v === nothing && error("Parameter $key=$(p[key]) is not a number (placeholder not filled in?)")
    T <: Integer && !isinteger(v) && error("Parameter $key=$(p[key]) must be an integer")
    return T(v)
end

"Compact number for folder names: 32.0 → \"32\", 0.001 → \"0.001\"."
fmtnum(x::Real) = isinteger(x) ? string(Int(x)) : string(round(x; sigdigits=6))

# ── run folders and provenance ──────────────────────────────────────────

run_dir(stage::String, name::String) = joinpath(RUNS_ROOT, stage, name)

stage1_vmc_name(N, n)    = "VMC_N$(N)_n$(fmtnum(n))"
stage2_vmc_name(N, n, h) = "VMC_N$(N)_n$(fmtnum(n))_h$(fmtnum(h))"

gitcmd(args...) = try readchomp(Cmd(`git --no-optional-locks -C $REPO $args`)) catch e; "unavailable: $e" end

"""
    start_run(dir, line) -> t0

Creates the run folder (refusing to reuse one that already has results, so
two runs never get mixed in one results file) and writes the parameter
line plus git commit, status and diff for provenance.
"""
function start_run(dir::String, line::AbstractString)
    isfile(joinpath(dir, "results.jld2")) &&
        error("$dir already has results.jld2 — delete or rename it to rerun this point.")
    mkpath(dir)
    write(joinpath(dir, "params.txt"), strip(line) * "\n")
    write(joinpath(dir, "git_commit.txt"),
          "commit: $(gitcmd("rev-parse", "HEAD"))\nbranch: $(gitcmd("rev-parse", "--abbrev-ref", "HEAD"))\n")
    write(joinpath(dir, "git_status.txt"), gitcmd("status", "--short") * "\n")
    write(joinpath(dir, "git_diff.patch"), gitcmd("diff", "HEAD") * "\n")
    write(joinpath(dir, "environment.txt"),
          "host: $(gethostname())\njulia: $(VERSION)\nthreads: $(Threads.nthreads())\n" *
          "slurm_job: $(get(ENV, "SLURM_JOB_ID", "-"))  array_task: $(get(ENV, "SLURM_ARRAY_TASK_ID", "-"))\n" *
          "start: $(now())\n")
    println("Run folder: $dir"); flush(stdout)
    return time()
end

"Appends key = value lines to <dir>/summary.txt (human-readable digest)."
function write_summary(dir::String, pairs)
    open(joinpath(dir, "summary.txt"), "w") do io
        for (k, v) in pairs
            println(io, rpad(string(k), 28), " = ", v)
        end
    end
    for (k, v) in pairs
        println(rpad(string(k), 28), " = ", v)
    end
    flush(stdout)
end

# ── statistics ──────────────────────────────────────────────────────────

"""
    block_analysis(x; min_blocks=50) -> NamedTuple

Blocking analysis of a correlated series on a doubling ladder of block
sizes, keeping at least `min_blocks` blocks per size. The error is read at
the plateau from the repo's `detect_plateau`, which requires σ(B) to stay
flat over the WHOLE remaining tail. `plateau_found = false` means no such
plateau existed and the largest block size was used (error then a lower
bound — the run is too short). τ_int (in samples) comes from
σ²_plateau = σ²_naive · 2τ_int, and n_indep = length/(2τ_int).
"""
function block_analysis(x::AbstractVector{<:Real}; min_blocks::Int=50)
    x = collect(Float64, x)
    n = length(x)
    Bs = Int[]; B = 1
    while n ÷ B >= min_blocks
        push!(Bs, B); B *= 2
    end
    length(Bs) < 3 && return (; mean=mean(x), err=NaN, B=0, plateau_found=false,
                                tau_int=NaN, n_indep=NaN, Bs, sigmas=Float64[])
    sigmas = [blocking_statistics(x, b)[2] for b in Bs]
    Bp = redirect_stdout(devnull) do
        detect_plateau(Bs, sigmas; window_size=3, rtol=0.1)
    end
    # detect_plateau returns the last block size when it finds no plateau;
    # a genuine plateau needs ≥ 3 points, so it can never start at Bs[end].
    found = Bp != Bs[end]
    err = blocking_statistics(x, Bp)[2]
    σ1 = std(x) / sqrt(n)
    τ = 0.5 * (err / σ1)^2
    return (; mean=mean(x), err, B=Bp, plateau_found=found, tau_int=τ,
              n_indep=n / (2τ), Bs, sigmas)
end

"""
    drift_check(x) -> (z, ok)

Equilibration / stationarity test: difference between the means of the
first and second halves of the series in units of their combined blocking
error. |z| > 3 flags a trend (not equilibrated, or still drifting).
"""
function drift_check(x::AbstractVector{<:Real})
    h = length(x) ÷ 2
    a, b = block_analysis(x[1:h]; min_blocks=20), block_analysis(x[h+1:2h]; min_blocks=20)
    z = (b.mean - a.mean) / sqrt(a.err^2 + b.err^2)
    return z, abs(z) <= 3
end

"""
    population_check(Nw_history, num_equil, target) -> NamedTuple

Walker count over the production part: mean, relative deviation from the
target, extremes. Flagged if the mean is off by > 5 % or it ever falls
below half the target.
"""
function population_check(Nw::Vector{Int}, num_equil::Int, target::Int)
    p = Nw[num_equil+1:end]
    m = mean(p)
    ok = abs(m / target - 1) <= 0.05 && minimum(p) >= target / 2
    return (; mean=m, std=std(p), min=minimum(p), max=maximum(p),
              rel_dev=m / target - 1, ok)
end

flag(ok::Bool) = ok ? "ok" : "FLAG"

# ── shared run pieces ───────────────────────────────────────────────────

"""
    vmc_production(trial, counts, L, steps, equil) -> (result, stats, delta)

Tunes the single-particle step to 50 % acceptance, equilibrates for
`equil` moves (discarded), then runs `steps` moves of production VMC with
energies measured once per sweep. Blocking statistics for all three
energy estimators.
"""
function vmc_production(trial, counts::NamedTuple, L::Float64, steps::Int, equil::Int)
    coords = init_random_config(counts, L)
    delta, coords = tune_delta(trial, coords, L; target_ratio=0.5, num_tune_steps=10^4, block_size=100)
    println("Tuned VMC step δ = $delta"); flush(stdout)
    eq = metropolis(trial, counts, equil, delta, L; coords_init=coords, progress=false, num_bins=100)
    result = metropolis(trial, counts, steps, delta, L; coords_init=eq.coords, progress=false, num_bins=100)
    st = (local_ = block_analysis(result.energies),
          drift   = block_analysis(result.energies_drift),
          lap     = block_analysis(result.energies_laplacian))
    return result, st, delta
end

"Consistency of the three VMC estimators: max pairwise |ΔE| in combined σ."
function estimator_consistency(st)
    pairs = ((st.local_, st.drift), (st.local_, st.lap), (st.drift, st.lap))
    return maximum(abs(a.mean - b.mean) / sqrt(a.err^2 + b.err^2) for (a, b) in pairs)
end

"""
DMC convergence digest: blocking of the production energy trace, a
first-half/second-half drift test (catches too-short equilibration, since
an unequilibrated start biases the first half), and walker-population
stability.
"""
function dmc_diagnostics(res, num_equil::Int, Nw::Int, N::Int)
    ba = block_analysis(res.E_history)
    z_prod, ok_prod = drift_check(res.E_history)
    pop = population_check(res.Nw_history, num_equil, Nw)
    return (; ba, z_prod, ok_prod, pop,
              E_per_N = ba.mean / N, err_per_N = ba.err / N)
end
