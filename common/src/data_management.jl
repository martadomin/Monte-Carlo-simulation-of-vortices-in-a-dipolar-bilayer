using Dates, JLD2

"""
    stage_data_root(stage_dir) -> String

Folder holding a stage's results and plots: `\$VORTEX_DATA/<stage>/` when that variable is set 
and the folder is a `Stage*` folder, otherwise `<stage_dir>/data/` (so benchmark runs keep 
their files in their run folder).
"""
function stage_data_root(stage_dir::AbstractString)
    name = last(splitpath(normpath(abspath(stage_dir))))
    (haskey(ENV, "VORTEX_DATA") && startswith(name, "Stage")) ? joinpath(ENV["VORTEX_DATA"], name) : joinpath(stage_dir, "data")
end

"""
    plots_dir(stage_dir) -> String

Folder for a stage's figures, next to its results.
"""
plots_dir(stage_dir::AbstractString) = joinpath(stage_data_root(stage_dir), "plots")

"""
    result_path(stage_dir, kind, params) -> String

Builds a deterministic path under `stage_data_root(stage_dir)/results/<kind>/`,
encoding `params` in the filename. One function, used by every stage's
scripts, so the naming convention and folder layout live in one place
instead of being hand-built separately in each script.

Floats are written with 10 significant digits, so the same physical value
computed two different ways (e.g. sqrt(30/0.25) vs sqrt(60/0.5)) maps to
the same file instead of differing in the last bit. Files saved before
this rounding existed used the full-precision repr; if only such a legacy
file exists, its path is returned instead, so old results stay readable
(and reruns keep appending to them).
"""
function result_path(stage_dir::String, kind::String, params::NamedTuple)::String
    root = stage_data_root(stage_dir)
    build(fmt) = joinpath(root, "results", kind,
                          "$(kind)_" * join(["$(k)$(fmt(v))" for (k,v) in pairs(params)], "_") * ".jld2")
    path   = build(v -> v isa AbstractFloat ? string(round(v; sigdigits=10)) : string(v))
    legacy = build(string)
    return (!isfile(path) && isfile(legacy)) ? legacy : path
end

"""
    save_run(path, params, result; overwrite=false)

Saves one run's raw result (a NamedTuple, e.g. from metropolis()/dmc())
to `path`, alongside its parameters and a timestamp.

- `overwrite=true`  → path is replaced entirely, starting fresh.
- `overwrite=false` (default) → if `path` already has runs saved, this one
  is added as a new entry rather than replacing what's there — useful for
  rerunning the same parameters to accumulate statistics or check
  reproducibility.
"""
function save_run(path::String, params::NamedTuple, result::NamedTuple; overwrite::Bool=false)
    mkpath(dirname(path))
    entry = (; params, result, timestamp=now())

    if overwrite || !isfile(path)
        jldsave(path; run_1=entry)
        return
    end

    n = jldopen(f -> length(keys(f)), path, "r")
    jldopen(path, "r+") do f
        f["run_$(n+1)"] = entry
    end
end

"""
    load_run(path; run=nothing)

Loads run(s) saved by save_run. With `run` omitted, returns every run in
the file as a Vector, in order. With `run` given, returns just that one
run's (; params, result, timestamp): an Int picks that entry, `:last`
picks the most recent one (what you want after a rerun appended to the
file — run 1 is the oldest).
"""
function load_run(path::String; run::Union{Int,Symbol,Nothing}=nothing)
    jldopen(path, "r") do f
        ks = sort(collect(keys(f)); by = k -> parse(Int, replace(k, "run_" => "")))
        run === nothing && return [f[k] for k in ks]
        run === :last   && return f[ks[end]]
        run isa Symbol  && error("Unsupported run=$run (use an Int or :last)")
        return f["run_$run"]
    end
end