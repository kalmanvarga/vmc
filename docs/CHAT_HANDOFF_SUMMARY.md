# Handoff summary: VMC electron gas in a cavity (sweep tooling and ACES runs)

## Project and code
- The user runs a variational Monte Carlo code, `heg_pf_vmc_accuracy_v5.f90`. It simulates a 3D homogeneous electron gas in a cavity (Pauli–Fierz coupling) with a cosine lattice potential.
- The main output is `ec` = E_c/N, the electron–photon correlation energy per electron, over a parameter grid.
- Project docs are attached to the Claude Project "VMC electron gas in cavity". They include START_HERE, the handover review, the N=32/N=54 analysis, and `analyze_parallel.py` / `run_tabc_parallel.py`.

## Physics conventions in the sweeps
- **Coupling.** λ(N) = λ_ref·√(54/N), so N·λ² is fixed across sizes and w̃ = √(ω² + Nλ²) is the same for every size.
- **Lattice depth.** vext_v = 1.3856·ω_pl(rs), where ω_pl = √(3/rs³), capped at 1.0 Ha. This gives 0.30 Ha at rs = 4.
- **Wavefunction parameter.** kappa_ph is fixed at 1.0. The earlier two-stage κ* scan was removed. κ* was observed to stay within 0.7–1.3.
- **Units.** ω_c is in Hartree atomic units, written as om_index/27.2.
  - The `--omega-*` flags are also in **Hartree**. Passing eV values by mistake caused one wasted run, which was cancelled and redone.
- **Seeds.** `--nseeds` defaults to 3, taken from the pool 101, 202, …, 1010.
- **N settings.** N=16 uses ncell 2 and ncut 6. N=54 uses 3 and 9. N=128 uses 4 and 12.
  - Other sizes are added with `--extra-n N:NCELL:NCUT`. Used so far: `32:3:9` and `108:4:12`.
  - Other settings are nblocks 40, nsteps 200, ndecorr 6, nequil 3000.
- **Scaling.** At fixed N·λ², the total N·ec should be about N-independent, while per-electron ec scales roughly as 1/N.
  - The user measured a median ec_32/ec_54 of 1.653, against the expected 1.688. That is about a 2% systematic offset in total energy, probably from the lattice mismatch.
- **Lattice mismatch.** N = 2·ncell³ keeps the lattice constant matched.
  - N=32 with ncell 3 is 1.19 electrons per cell.
  - N=108 with ncell 4 is 1.69 electrons per cell, about 5.5% off in lattice constant.

## Scripts built (in /mnt/user-data/outputs)
- `run_production_sweep.py`: single-machine, 32-CPU global pool with per-grid-point analysis and resume. It is used for CPU-only runs.
- `submit_sweep.py`: TORQUE version, Python 3.4 compatible. The user is keeping it for the future only.
- **`sweep_slurm.py`**: the SLURM version for the TAMU **ACES** cluster.
  - It runs one array task per node. Ownership of grid points is fixed at submit time in `config.json`.
  - Worker output goes to node-local `$TMPDIR`. Scratch keeps about 5 files per grid point: `raw_results.csv`, `kappa_scan.csv`, `summary.txt`, and `outputs.tar.gz`.
  - Resume works by rerunning the same command with the same `--outdir` after the array has ended.
  - The `--stop-margin` flag (minutes, default 60) stops tasks from starting new grid points before walltime.
  - The resume key is `(N, rs, lambda_ref, om_index, ntwist)`.
  - `sweep_results.csv` columns: `N,rs,lambda_ref,lambda_N,omega_c,om_index,ntwist,kappa_ph,vext_v,omega_pl,nseeds,ec,ec_se,run_ok`.
- `plot_sweep.py` and `plot_sweep_colab.ipynb`: plot E_c against ω and against λ.
- `compare_N32_N54.py` and `compare_N32_N54_colab.ipynb`: compare ec between two sweep CSVs.
  - Points are matched on `(rs, lambda_ref, om_index, ntwist)`.
  - By default they compare total N·ec, with `--quantity per_electron` as the alternative.
  - Each point gets a status of AGREE (within 1%), AGREE_WITHIN_ERR (the gap is covered by 2σ), DISAGREE, or UNDEFINED.
  - The summary reports signed and absolute percent differences, with breakdowns by ntwist, λ and ω.
- **`compare_N54_N108_colab.ipynb`**: newly made, the same notebook with A = N=54 and B = N=108. It was tested on synthetic data only, not on the user's files or in Colab itself.
  - It prints a diagnostic of which `rs`, `lambda_ref`, `om_index` and `ntwist` values each file has, and which are shared, if no grid points match.

## ACES environment and settings
- **Partition and limits.** Partition `cpu`, 96 cores and 488 GB per node, 3-day maximum walltime, 40 running jobs per user.
- **Quotas and allocation.** Account YOUR_ACCOUNT. Scratch quota 250,000 files / 1 TB. SU balance was 483,257 before the N=54, N=32, N=16 and N=108 sweeps.
- **Modules and flags.** Modules `GCC/15.2.0;Python/3.14.2;OpenBLAS/0.3.32`. Use `--lapack=-lopenblas` (the equals form is required, since argparse rejects a value starting with `-`).
- **Timings.** An N=54 worker takes about 0.34 h. An N=108 worker takes about 1.5 h, measured from the log.
- **Typical submit command** (N=108 shown):
```bash
python3 sweep_slurm.py --N 108 --extra-n 108:4:12 --ntwist 8,27 --nodes 20 \
  --time 72:00:00 --stop-margin 240 --account YOUR_ACCOUNT \
  --module-load "GCC/15.2.0;Python/3.14.2;OpenBLAS/0.3.32" --lapack=-lopenblas \
  --src ./heg_pf_vmc_accuracy_v5.f90 --analyzer ./analyze_parallel.py \
  --outdir $SCRATCH/sweep_N108
```

## Current state of the runs
- **N=54, N=32 and N=16.** Submitted with default-style grids (rs 1–10 in 0.5 steps, λ_ref 0.1–1.5 in 0.1 steps, om_index 1–10). N=32 and N=54 results were already compared.
- **N=108.** The first pass is running as job **2273060**, 20 tasks.
  - The user's edited script defaults are rs 2–8 step 0.5, λ_ref 0–0.05 step 0.01, ω 1/3 to 5.2 step 1/3 Ha. This gives 2,340 grid points, which is 117 per node, or about 123k workers.
  - The first pass will not finish in 72 h. About 97 h is needed per node, so a second pass of about 29 h on 20 nodes is expected, for a total of about 190k SU.
  - The 390 λ_ref = 0 points are wasted compute. Starting at `--lambda-min 0.01` skips them. The ω grid never actually reaches 5.2 Ha, because it rounds to multiples of 1/27.2 and tops out at index 135 (4.963 Ha).
- **Safe queuing of the second pass** (the user wants the running job unaffected):
  1. Confirm all 20 tasks are RUNNING.
  2. Run `sweep_slurm.py` with the same physics and grid flags plus `--no-submit`. Only `--nodes` and `--time` may change.
  3. Run `sbatch --dependency=afterany:2273060 $SCRATCH/sweep_N108/run_array.sbatch`.
  4. Check with `scontrol show job <newid> | grep -i dependency`.
  - Never submit without `--no-submit` while the first array runs. Don't change the physics flags on an existing outdir.
