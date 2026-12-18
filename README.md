# Monte Carlo simulation of vortices in a dipolar bilayer

Variational (VMC) and diffusion (DMC) Monte Carlo for bosonic dipoles in 2D,
built up in three stages:

1. **Stage 1 — single layer.** 2D dipolar Bose gas, benchmarked against the
   Astrakharchik et al. (PRL 2007) equation of state.
2. **Stage 2 — bilayer.** Two layers at separation `h`, with the interlayer
   Jastrow factor obtained from the two-body (dimer) problem by a shooting
   method. Energy vs. `h` compared with the dimer binding energy ε_b/2.
3. **Stage 3 — vortices.** One vortex per layer, imposed in the fixed-phase
   approximation (phase `ℓθ` → one-body potential `ℓ²/(2ρ²)` plus a vortex
   factor in |Ψ_T|), with the layer-B vortex offset by `d` from layer A's.

Units: lengths in `r₀ = m C_dd / (4πħ²)`, energies in `ħ²/(m r₀²)`.
The density parameter is `nr0_sq = n r₀²` with `n = N/L²` (for the bilayer,
`N` counts both layers, so each layer is at `nr0_sq/2`).

## Layout

```
common/src/        shared engine, included via CommonCore.jl
  metropolis.jl      VMC sampler, step-size tuning, VMC snapshot sampling
  dmc_sampler.jl     linear / quadratic DMC driver
  jastrow_*.jl       intra-layer (u_AA) and inter-layer (u_AB) Jastrow factors
  shooting_method.jl dimer ODE: ε_b(h) and the f_AB interpolants
  stats.jl           blocking, plateau detection, weighted extrapolations
  data_management.jl result_path / plots_dir / save_run / load_run
common/tests/      tests.ipynb — unit and regression tests for common/

StageN_*/
  config.jl          the stage's parameters (edit here)
  main_VMC.jl        VMC pipeline (optimization + production)
  main_DMC.jl        DMC pipeline (Δτ study + walker-number study)
  final_*.jl         standalone plots combining saved VMC and DMC results
  src/               the stage's trial wavefunction (+ helpers)
  scripts/           steps included by main_*.jl — not meant to run alone
  data/              results (.jld2) and plots, only if VORTEX_DATA is not set — not tracked

benchmarks/stage1_2/ Stage I/II benchmark drivers (local + SLURM), analysis.jl, paper_figures.jl

data/                link to the synced data folder (see "Where the data lives") — not tracked
```

Every trial wavefunction implements the interface in
`common/src/trial_wavefunction.jl` (`logpsi`, `Δlogpsi`, `energy_estimators`,
`init_observables`, `record_observables!`); the samplers only talk to that.

## Running

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'     # once
julia --project=. -t auto Stage1_2D_Dipol_System/main_VMC.jl
julia --project=. -t auto Stage1_2D_Dipol_System/main_DMC.jl
```

`-t` matters: parameter sweeps and DMC walkers run on threads. The Stage 2
figures use the PGFPlotsX backend, which needs a LaTeX installation.

### Order and dependencies between stages

Later stages load earlier stages' saved results instead of recomputing them,
so run them in this order:

| Run | Needs |
|---|---|
| Stage1 `main_VMC.jl` | — (optimizes `R_match`, production VMC) |
| Stage1 `main_DMC.jl` | Stage1 VMC at the same `nr0_sq` |
| Stage2 `main_VMC.jl` | Stage1 VMC with `N = num_part/2` at `nr0_sq/2` (for `R_match` and the single-layer reference) |
| Stage2 `main_DMC.jl` | Stage2 VMC for every `h` |
| Stage3 `main_VMC.jl` | Stage1 as for Stage2, plus Stage2 VMC (`R0`) at the same `num_part, nr0_sq, h` |
| Stage3 `main_DMC.jl` | Stage3 VMC for every `d` |
| Stage3 `main_single_vortex.jl` | — (one layer, one vortex, set in `config_single.jl`; optimizes `R_match` if Stage1 has none at that `N`, `L`) |

For example, Stage 2 at `num_part = 60, nr0_sq = 0.5` needs Stage 1 run at
`num_part = 30` with `0.25` in `nr0_sq_vals`.

## Method notes

- **VMC.** Single-particle Metropolis; energies and observables are measured
  once per sweep. Errors come from a blocking analysis with automatic plateau
  detection. Three energy estimators (local, drift, Laplacian) are recorded;
  they must agree within error, which is a consistency check on the Jastrow
  derivatives.
- **Variational parameters.** `R_match` (Stage 1) and `R0` (Stage 2) are chosen
  by a coarse + fine energy sweep.
- **DMC.** Walkers start from independent VMC snapshots. The base time step
  comes from tuning all-particle moves to 50% acceptance; every run in a
  stage covers the same imaginary time `τ_total`. The final energy is
  extrapolated to Δτ → 0 (linear or quadratic in Δτ, matching the algorithm)
  and then to 1/N_walkers → 0. Errors are blocking errors.
- **Vortex DMC (single layer).** The drift diverges as 1/r at the core, so these
  runs use linear DMC with a capped drift (`dmc(...; drift_cap=true)`). Off by default; not
  available with quadratic DMC. Tests: `Stage3_Vortex_Excitations/tests/runtests.jl`.
- **Tail corrections** for interactions beyond `L/2` are added at the
  analysis stage, not inside the samplers.

## Results on disk

`save_run` appends a new `run_k` entry to an existing file unless called with
`overwrite=true`; loaders use `load_run(path; run=:last)` so they always read
the most recent run. File names encode the parameters (floats to 10
significant digits), so a run with different parameters never overwrites
another.

## Where the data lives

Results are not tracked by git. By default they are written inside the repo
(`<Stage>/data/results/` and `<Stage>/data/plots/`, `benchmarks/stage1_2/runs/`). If these environment variables are set, they go there instead:

| Variable | Results of | Example |
|---|---|---|
| `VORTEX_DATA` | Stages 1–3 (`result_path`) → `$VORTEX_DATA/<Stage>/results/ and plots/` | `E:\research-data\vortex` |
| `BENCH_RUNS` | benchmarks (`lib.jl`, `analysis.jl`) | `$VORTEX_DATA/benchmarks/stage1_2/runs` |

Only `run_local.sh` logs stay inside the repo. The data folder is synced between machines with Syncthing; a link `data/` in the repo root (`New-Item -ItemType Junction -Path data -Target $env:VORTEX_DATA` on Windows,
`ln -s "$VORTEX_DATA" data` on Linux) makes it browsable in the editor. `data/legacy_txt_pipeline/` holds `.txt` output of the pre-refactor scripts, which the current code does not read.
