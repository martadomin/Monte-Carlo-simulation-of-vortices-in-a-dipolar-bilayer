# Stage I / II benchmarks (VMC + quadratic DMC)

Regenerates the single-layer (Astrakharchik et al., PRL 98, 060405 (2007))
and bilayer (Macià et al., PRA 90, 043623 (2014)) benchmarks with the
refactored code. Units: r₀ and ħ²/(m r₀²). `n` is n r₀²; in Stage II it is
the **total** density (each layer has n/2).

## Files

| File | Role |
|---|---|
| `lib.jl` | parameter parsing, run folders + provenance, blocking / τ_int / drift / walker checks |
| `stage1_vmc.jl`, `stage1_dmc.jl` | one Stage I point (VMC: R_match optimization + production; DMC: Δτ = κ/n) |
| `stage2_vmc.jl`, `stage2_dmc.jl` | one Stage II point (VMC: R0 optimization + production + Δτ_tuned; DMC: Δτ = factor·Δτ_tuned or absolute) |
| `eps_b.jl` | free-dimer ε_b(h) with r_max → large (the in-box value at r_max = L/2 is too deep at large h) |
| `*.sbatch` + `run_task.sh` | SLURM arrays: array index = line of the parameter file |
| `params/*.txt` | one run per line, `key=value`; UPPER-CASE placeholders must be filled first |

Each run writes `runs/<stage>/<name>/` with `params.txt`, `git_commit.txt`,
`git_status.txt`, `git_diff.patch`, `environment.txt`, `results.jld2` and a
human-readable `summary.txt` (energies, tail, acceptance, plateau flag,
τ_int, number of independent samples, half-vs-half drift, walker population,
wall time per walker-step). Lines marked `FLAG` need a look.

Do not edit the repo's source while jobs are queued: jobs use the code as
it is when they start (the recorded diff shows what that was).

## Order (submit from this folder)

1. **R** — reproducibility vs the old code + timing pilot:
   `stage1_vmc_R` → `stage1_dmc_R`, `stage2_vmc_R` (needs S1 task 3) → `stage2_dmc_R`; `eps_b` in parallel.
2. **A, B1, D** — Stage I VMC (`stage1_vmc_A`), Δτ study (`stage1_dmc_B1`, needs A),
   Stage II VMC (`stage2_vmc_D`, needs A tasks 11–12), Stage II Δτ study (`stage2_dmc_E1`, needs D).
3. Fill `KAPPA`, `KAPPA_HALF`, `FACTOR`, `STEPS`, `EQUIL`, `DTAU`, then
   **B2/B3, C, E2/E3**.
