# 3D electron gas in a cavity: VMC code, sweep tooling and analysis

Variational Monte Carlo (Pauli–Fierz Hamiltonian, velocity gauge, periodic cosine lattice potential,
Coulomb interactions) for the electron–photon correlation energy per electron,
`ec = E_c/N`, over a grid of (N, r_s, λ, ω_c, twist count).  The files here let you
(1) build and test the code, (2) rerun the parameter sweeps on a Slurm cluster, and
(3) analyse the resulting `sweep_results.csv` files.

## 1. Folder layout

```
code/        everything needed to RUN calculations (run from inside this directory)
  heg_pf_vmc_accuracy_v5.f90   the Fortran VMC code
  sweep_slurm.py               multi-node Slurm sweep launcher (used for the N=32/54/108 results)
  analyze_parallel.py          per-grid-point statistics (called by the sweep; needs no installs)
  run_tabc_parallel.py         single-system twist-averaging launcher (used by run_production_sweep.py)
  run_production_sweep.py      single-machine version of the sweep (no scheduler)
  submit_sweep.py              TORQUE/PBS version (Python 3.4 compatible). NOT used for the results; untested
                               on a real cluster by the authors of this folder
analysis/    post-processing of sweep_results.csv
  compare_N32_N54.py, compare_N32_N54_colab.ipynb, compare_N54_N108_colab.ipynb
  plot_sweep.py, plot_sweep_colab.ipynb
  accuracy_report.py           the detailed accuracy report for one TABC run (used in the N=54 accuracy test)
tests/       local_smoke_test.sh (end-to-end check without a scheduler) and the original N=54 test input
docs/        project notes: START_HERE.md first, then REVIEW_..., PATCH_NOTES_..., results
data/        Contains the full datasets from the ACES runs (see data/README.md for information on how to access these large files)
```

`docs/START_HERE.md` and the other notes were written inside a Claude project and refer to paths
like `claude/code/...`; those correspond to `code/`, `analysis/` and `docs/` here.

## 2. Requirements

| for | needs |
|---|---|
| building the code | `gfortran` (tested with GCC 15.2 on the cluster and the Ubuntu 24.04 gfortran locally) and a LAPACK/BLAS (OpenBLAS: `-lopenblas`) |
| `code/*.py` sweep launchers | Python ≥ 3.6, **standard library only** (tested on 3.13 locally, 3.14.2 on the cluster) |
| `analysis/compare_N32_N54.py` | Python 3, standard library only |
| `analysis/plot_sweep.py`, the notebooks | `pandas`, `matplotlib` (the notebooks run on Google Colab as they are) |

## 3. Build and quick check (do this first)

Compile by hand to confirm your toolchain (about 4 s):

```bash
cd code
gfortran -O2 -march=native -o heg_pf_vmc heg_pf_vmc_accuracy_v5.f90 -lopenblas
```

Use `-llapack -lblas` instead if you have reference LAPACK/BLAS.  On clusters that provide no system
BLAS (ACES does not), load an OpenBLAS module built with the same compiler as GCC, e.g.
`module load GCC/15.2.0 OpenBLAS/0.3.32`, and keep that module loaded at run time.

Then run the end-to-end check, which needs no scheduler.  It compiles the code, runs one small grid point
(N=16, r_s=4, λ_ref=0.1, ω=1 eV, 1 twist, 2 seeds) through the real sweep machinery and checks the
result.  It takes about 2 minutes on 2 cores:

```bash
bash tests/local_smoke_test.sh               # or: bash tests/local_smoke_test.sh "-llapack -lblas"
```

It ends with `SMOKE TEST PASSED N=16 ec=-4.1e-03 ...`.  The value was about −4.13e-3 ± 4e-5 in our
run (statistical noise, so expect it to agree within a few error bars, not to every digit).

## 4. Running a sweep on a Slurm cluster

`sweep_slurm.py` was written for TAMU HPRC **ACES** (partition `cpu`, 96 cores and 488 GB per node,
3-day limit, 40 running jobs per user, 250,000-file scratch quota).  On another cluster change the
flags below (partition, cores, memory, modules); the script itself needs no edits.

How it works:
- Every grid point is a set of independent workers (twists × seeds).  A grid point is owned by exactly
  **one array task = one node**; its workers run in parallel on that node's cores.
- The node compiles the Fortran itself into node-local `$TMPDIR` (so the build matches the node's CPU).
- Worker output stays in `$TMPDIR`; only ~5 files per finished grid point reach `--outdir`
  (`raw_results.csv`, `kappa_scan.csv`, `summary.txt`, `outputs.tar.gz`) plus one row in
  `sweep_results.csv`.  This is what keeps a 5,700-point sweep near 29,000 files.
- Which node owns which grid point is fixed at submit time in `<outdir>/config.json`.

Always do a dry run first (writes nothing, shows grid size, worker count, file count and SU estimate):

```bash
cd code
python3 sweep_slurm.py --dry-run --N 54 --ntwist 8,27 --nodes 20 --time 72:00:00 --outdir $SCRATCH/sweep_N54
```

Then a one-node test on the real cluster (finds module/BLAS problems cheaply):

```bash
python3 sweep_slurm.py --nodes 1 --N 16 --ntwist 1 \
    --rs-min 4 --rs-max 4 --lambda-min 0.1 --lambda-max 0.1 \
    --omega-min 0.0367647 --omega-max 0.0367647 \
    --time 01:00:00 --account YOUR_ACCOUNT \
    --module-load "GCC/15.2.0;Python/3.14.2;OpenBLAS/0.3.32" \
    --lapack=-lopenblas \
    --src ./heg_pf_vmc_accuracy_v5.f90 --analyzer ./analyze_parallel.py \
    --outdir $SCRATCH/sweep_test
tail -f $SCRATCH/sweep_test/sweep.log
```

Gotchas that cost us time:
- Write `--lapack=-lopenblas` with an **equals sign**; `--lapack -lopenblas` is rejected by argparse.
- `--module-load` is a **semicolon-separated** list, loaded inside the job script.
- **`--omega-min/--omega-max/--omega-step` are in Hartree, not eV.**  Passing eV values silently runs
  frequencies 27× too high.  The default range is 1–10 eV written in Hartree.
- Frequencies are rounded to multiples of 1/27.2 Ha (`om_index` = ω·27.2, rounded); you cannot request
  arbitrary values, and a requested upper bound is not reached if it is not on that lattice.
- Do not use ω = 0 (the code divides by ω_c).
- `--nodes` is the number of array tasks, each on one whole node (`--cores-per-node` cores each).  Fewer cores
  per task (e.g. `--cores-per-node 48 --mem 240G`) usually starts sooner on a busy cluster.
- Tasks stop starting new grid points `--stop-margin` minutes before the walltime.  Set it longer than one
  worker's run time (default 60 min is fine for N≤54; we used 240 for N=108).

### Stopping and resuming
Finished grid points are rows in `sweep_results.csv` and are skipped on a rerun.  To resume after the
array ended (walltime, cancel, node failure): **rerun the same command with the same `--outdir`**, but only
after every task of the old array has exited (`squeue -u $USER`), because a submission rewrites `config.json`,
which running tasks depend on.  A task killed hard loses only its grid points that were in progress.
To queue a follow-up automatically, write the scripts with `--no-submit` and
`sbatch --dependency=afterany:<array job id> <outdir>/run_array.sbatch`.
Do not change physics flags (`--N`, `--extra-n`, `--nseeds`, `--kappa-ph`, `--vext-*`) on an outdir that
already holds results, or the CSV will mix settings.

## 5. The three sweeps in the results

Each size goes in its **own** `--outdir`.  Cost per worker was measured at ≈0.34 h (N=54) and ≈1.5 h
(N=108); N=32 was not timed separately.

| size | lattice | grid | grid points | workers (3 seeds) |
|---|---|---|---|---|
| N=54 | ncell 3, ncut 9 | script defaults: r_s 1–10 (step 0.5), λ_ref 0.1–1.5 (step 0.1), ω 1–10 eV (1 eV), ntwist 8,27 | 5,700 | 299,250 |
| N=32 | ncell 3, ncut 9 (`--extra-n 32:3:9`) | same defaults | 5,700 | 299,250 |
| N=108 | ncell 4, ncut 12 (`--extra-n 108:4:12`) | r_s 2–8 (0.5), λ_ref 0–0.05 (0.01), ω 1/3–5.2 Ha (step 1/3), ntwist 8,27 | 2,340 | 122,850 |

**Please check each sweep's saved `config.json` against this table**: it records the grid that was actually
run, and the N=108 grid differs from the script defaults.

```bash
# N = 54 (and, with --N 32 --extra-n 32:3:9, N = 32)
python3 sweep_slurm.py --N 54 --ntwist 8,27 --nodes 20 --time 72:00:00 --account YOUR_ACCOUNT \
    --module-load "GCC/15.2.0;Python/3.14.2;OpenBLAS/0.3.32" --lapack=-lopenblas \
    --src ./heg_pf_vmc_accuracy_v5.f90 --analyzer ./analyze_parallel.py --outdir $SCRATCH/sweep_N54

# N = 108  (grid flags written out; the original run had these as edited script defaults)
python3 sweep_slurm.py --N 108 --extra-n 108:4:12 --ntwist 8,27 --nodes 20 \
    --time 72:00:00 --stop-margin 240 --account YOUR_ACCOUNT \
    --rs-min 2 --rs-max 8 --rs-step 0.5 --lambda-min 0 --lambda-max 0.05 --lambda-step 0.01 \
    --omega-min 0.3333333 --omega-max 5.2 --omega-step 0.3333333 \
    --module-load "GCC/15.2.0;Python/3.14.2;OpenBLAS/0.3.32" --lapack=-lopenblas \
    --src ./heg_pf_vmc_accuracy_v5.f90 --analyzer ./analyze_parallel.py --outdir $SCRATCH/sweep_N108
```

(`dry-run` on these two gives 5,700 and 2,340 grid points, matching the table.)  Sweeps with different
`--nodes`/`--time` give the same results; they differ only in how the work is spread.  N=108 needed more than
one 72 h submission, i.e. a rerun of the same command after the first array ended.

## 6. Output format

`<outdir>/sweep_results.csv`, one row per grid point:

`N, rs, lambda_ref, lambda_N, omega_c, om_index, ntwist, kappa_ph, vext_v, omega_pl, nseeds, ec, ec_se, run_ok`

- `ec` = E_c/N (Hartree, per electron) averaged over twists and seeds; `ec_se` = its standard error across seeds.
- `omega_c` is in Hartree (= `om_index`/27.2); `lambda_N` is the λ actually used for that N.
- Keep only `run_ok == 1` rows (the analysis tools do).

## 7. Conventions to know before interpreting results

- **Coupling scaling.** `lambda_N = lambda_ref·sqrt(54/N)`, i.e. N·λ² is the same for every size, so the
  dimensionless coupling (w̃² = ω² + Nλ²) is held fixed across N.  At fixed N·λ² and ω the perturbative
  energy scales as N·λ²/w̃, so **total energy N·ec is roughly N-independent while per-electron `ec` goes as 1/N**.
  The comparison tools therefore compare N·ec by default.
- **Lattice depth.** `vext_v = 1.3856·ω_pl(r_s)` with `ω_pl = sqrt(3/r_s³)`, capped at 1.0 Ha (the cap is
  hit for r_s ≤ 1.5; the sweep prints which r_s are capped).  This gives 0.30 Ha at r_s = 4, the value used in
  the validated N=54 runs.  The lattice potential is what makes E_c nonzero (it is exactly zero for a
  homogeneous gas).
- **κ.** The wavefunction parameter is fixed at `kappa_ph = 1.0` for the whole sweep (the variational optimum
  κ* was found within 0.7–1.3 in the accuracy test).  The multi-κ scan stage was dropped for speed, so
  reported values are at κ = 1, not at the per-point optimum.
- **Seeds/twists.** `--nseeds` independent seeds (default 3; 6 or more for publication-quality error bars);
  twists are Monkhorst–Pack grids of 8 or 27 points; every worker has a unique RNG seed.
- **Lattice mismatch.** N = 2·ncell³ keeps the same lattice constant relative to r_s (N=16, 54, 128).
  N=32 (ncell 3: 1.19 electrons/cell) and N=108 (ncell 4: 1.69 electrons/cell, ≈5.5 % off) do not, so a few-percent
  systematic offset between those sizes and the rest of the series can be physical.  Earlier N=32 vs N=54 data
  showed about a 2 % offset in the total energy.
- λ_ref = 0 grid points have zero correlation energy by construction; exclude them from fits.

## 8. Analysis

```bash
# percent difference of total energy between two sweeps, matched on (rs, lambda_ref, om_index, ntwist)
python3 analysis/compare_N32_N54.py data/N32_sweep_results.csv data/N54_sweep_results.csv
python3 analysis/compare_N32_N54.py --help          # --quantity, --basis options

# plots (E_c vs ω per λ, and vs λ per ω) for one N, twist count and r_s
python3 analysis/plot_sweep.py data/N54_sweep_results.csv --N 54 --ntwist 27 --rs 4.0
```

The same comparisons run on Google Colab (upload the CSVs when prompted) via
`compare_N32_N54_colab.ipynb`, `compare_N54_N108_colab.ipynb` and `plot_sweep_colab.ipynb`.

**Important:** a comparison only covers grid points present in *both* files.  The N=108 sweep used
λ_ref ≤ 0.05 and ω indices 9, 18, …, 135, while the N=54 sweep used λ_ref ≥ 0.1 and indices 1–10, so these two
files have **no grid points in common** and `compare_N54_N108_colab.ipynb` will report that (and list the
values each file has).  To compare N=54 with N=108, rerun one of them on the other's grid.

## 9. Single-machine or other schedulers

- `code/run_production_sweep.py`: same sweep on one machine with a process pool (no scheduler), e.g.
  `nohup python3 run_production_sweep.py --exe ./heg_pf_vmc_accuracy_v5 --outdir results/sweep --nseeds 3 --jobs 32 > sweep.log 2>&1 &`
  (needs a compiled executable next to it).  It only knows N = 16, 54, 128 (`N_SETTINGS` in the file).
- `code/submit_sweep.py`: TORQUE/PBS variant (Python 3.4, no pandas).  Not used for the reported results.

## 10. Known limitations

- `sweep_slurm.py` was tested on ACES (full runs) and locally with the smoke test; it has not been run on other Slurm sites.
- With 3 seeds the error bars carry roughly 70 % uncertainty themselves; use more seeds for quoted results.
- Values are at fixed κ = 1, not optimised per point.
- The Fortran code writes diagnostic files `gr.dat`, `sk.dat`, `nph.dat` into its working directory.  `sweep_slurm.py` in this
  folder runs each worker in its own directory so they no longer collide (the version used for the original runs ran them all in the
  submit directory; this never affected `ec`).  `run_production_sweep.py` and `run_tabc_parallel.py` still run workers in the
  launch directory, so launch them from a scratch directory and expect these three files to be overwritten there.
- Compiler flags are `-O2 -march=native`; the review notes in `docs/REVIEW_vmc_handover_2026-09-15.md`
  discuss further code-level items (e.g. the Jastrow cutoff discontinuity).
# vmc
