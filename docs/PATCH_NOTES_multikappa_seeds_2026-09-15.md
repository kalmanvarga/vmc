# Patch notes: multi-κ correlated estimator + per-worker seeds (2026-09-15)

Applies to `heg_pf_vmc_accuracy_v5`. Source file name is unchanged; all
existing inputs and output lines keep working. Apply with
`git apply v5_multikappa_seeds.patch` (or copy the patched files).

## 1. Fortran: E_c at the variational optimum κ* (`src/heg_pf_vmc_accuracy_v5.f90`)

New namelist variables

| name | default | meaning |
|---|---|---|
| `nkappa` | 0 | number of κ grid points (0 = off, ≤ 64); needs `corr_ref=.true.` and `kappa_ph≠0` |
| `kappa_min` | 0.4 | first grid point |
| `kappa_max` | 1.6 | last grid point |

What it does. The correlated-sampling walk is driven by the κ=0 wavefunction,
so E(κ) for any κ can be evaluated on the *same* configurations. For each
measurement `corr_measure` now additionally rebuilds the Slater matrices at
each grid κ and accumulates ⟨w_κ E_L,κ⟩, ⟨w_κ⟩, ⟨w_κ²⟩ (with block and twist
bookkeeping mirroring the existing single-κ path). `kappa_scan_report`
(called from `corr_report`) prints

- a table of E_c(κ) ± error and ESS/N per grid point (`#KSCAN` lines),
- a weighted least-squares fit E_c = bκ + cκ² (through the origin, since κ=0
  is the product state),
- κ* = −b/2c and E_c(κ*) = −b²/4c with a leave-one-block-out jackknife
  error, inflated by the autocorrelation factor of the grid point nearest κ*
  (`#KOPT kappa* se(kappa*) Ec* se(Ec*) g`),
- the ratio E_c(kappa_ph)/E_c(κ*) together with the parabola prediction
  κ_ph(2κ*−κ_ph)/κ*², as a self-consistency check.

The original `E_c,el-ph /N =` line (at the input `kappa_ph`) is unchanged, so
old parsers still work.

Start-up fix found while testing. In `corr_ref` mode the initial
`build_slater()`/`photon_heatbath()` ran at κ = `kappa_ph` *before* κ was set
to zero, so (i) the Sherman–Morrison chain began from the inverse of the
dressed determinant and was inconsistent with the κ=0 rows for the first
≤ `nrefresh` = 20 equilibration sweeps, and (ii) the κ≠0 heat bath drew one
extra random number, so the whole trajectory depended on the value of
`kappa_ph` even though the walk is at κ=0. Neither affects the equilibrium
distribution (3000 equilibration sweeps absorb it), so existing production
results are not invalidated, but it silently broke common-random-numbers
comparisons between runs with different `kappa_ph`. The patch re-seeds and
rebuilds at κ=0 after `kappa_run` is set. Verified: a single run at
`kappa_ph=1.5` and the κ=1.5 grid point of a `kappa_ph=0.2, nkappa=6` run are
now bitwise identical (E_c, ESS and tuned τ), which is also the end-to-end
check that the grid path evaluates exactly what a dedicated run would.

The sampled photon-moment diagnostics (`sum_q2`,
`sum_pq2`) are saved/restored around the grid loop so `photon_report` still
refers to `kappa_ph` only. A redundant second `build_slater()` in
`corr_measure` was removed (no effect on results: verified bitwise on the N=2
validation input).

Cost: one `build_slater` + one `local_energy` per grid point per
measurement. On the N=54 production input each measurement is preceded by
`ndecorr=6` sweeps, so `nkappa=7` roughly doubles the wall time per worker
(measured: 163 s → 300 s for the short test run with `nkappa=6`, `ndecorr=2`).
Far cheaper than separate runs, and the κ-dependence is noise-free relative
to the individual error bars because every point shares the configurations.

Test on the N=54, λ=0.10 representative input (short statistics, one twist,
seed 101, grid 0.5…1.5):

```
kappa*                =     1.0540 +/-  0.1266
E_c,el-ph /N (kappa*) =   -9.20013E-04 +/-   7.927E-05
E_c(kappa_run)/E_c(kappa*) =   0.3458   (parabola predicts  0.3435)
E_c,el-ph /N (kappa_ph=0.2)  =   -3.18153E-04 +/-   4.730E-05
```

κ* agrees with the independent six-run scan in the review (κ* = 1.04); the
absolute E_c values of these 160-measurement test runs scatter by more than
their block errors suggest (see review §4) and should not be compared to the
production numbers.

Caveats
- The jackknife uses block means of the ratio estimator; with few blocks
  (< ~10) the κ* error is rough. Production (60 blocks, 27 twists) is fine.
- If κ* falls outside `[kappa_min, kappa_max]` a warning is printed; shift
  the grid rather than trusting the extrapolation. κ* is expected near 1 at
  weak coupling and to drift downward as η grows, so a grid 0.4…1.6 is a
  reasonable default; re-check at λ=0.20 and N=128.
- E_c(κ*) is the minimum of the *fitted parabola*. E(κ) is exactly a
  polynomial of degree 2N in κ, not quadratic, but for these couplings the
  deviation is far below the error bars (all six grid points fit within
  noise). If the residuals ever become significant, switch to a cubic or just
  take the lowest grid point.
- `use_r2`/Fock paths are untouched.

## 2. Launcher: unique RNG seed per worker (`scripts/run_tabc_parallel.py`)

- Worker seed = `base_seed*1000 + twist_index` (the Fortran `rng_seed`
  scrambles it with a 64-bit multiplier, so adjacent integers give unrelated
  streams). `--common-seeds` restores the old shared-seed behaviour for a
  deliberate sharp twist-convergence comparison.
- Worker-owned keys (`ntwist`, `twist_mode`, `theta`, `seed`) are stripped
  from the template before the overrides are appended; the generated namelist
  no longer relies on processor-dependent handling of duplicated names.
- `raw_results.csv` gains `worker_seed`, `ec_pt`, `kappa_opt`,
  `kappa_opt_se`, `ec_opt`, `ec_opt_se`; the `seed` column remains the *base*
  seed so the analyzer groups by independent replica. A new `kappa_scan.csv`
  holds every `#KSCAN` row.
- `parse_log` uses anchored regexes and the machine-readable lines.
- `--shard I/M` runs only every M-th worker (for SLURM job arrays sharing one
  `--outdir`); a final call without `--shard` merges the CSVs in resume mode.

## 3. Analyzer (`scripts/analyze_parallel.py`)

- Headline is the SE across base seeds (each seed averaged over its twists),
  for E_c(kappa_ph), E_c(κ*) and κ*. The twist-mean scatter is printed as a
  convergence diagnostic and explicitly labelled "not an error".
- Warns when fewer than 6 seeds are present, and when the within-seed twist
  scatter is < 0.5× the worker error (the common-random-numbers signature of
  the old launcher: 0.08 in the existing `results/raw_results.csv`).

## 4. Validation (`scripts/validate_parallel.sh`, `inputs/parallel_smoke.in`)

Now also asserts unique worker seeds, that all workers finished, that the κ
grid was parsed for every worker, and that `kappa_scan.csv` has
`16 × nkappa` rows. Passes.

## 5. Coset block structure: ~200-850x on setup, ~2x on the Monte Carlo

`v_ext = -v sum_d cos(2 pi ncell x_d / L)` couples plane wave n only to
n +- ncell*e_d, which preserves n mod ncell. The one-body Hamiltonian is
therefore block diagonal over the ncell^3 residue classes, and the code was
building and `zheev`-ing the full dense nbasis x nbasis matrix.
`orbitals_vext_init` now builds and diagonalizes each block, then merges and
globally sorts the eigenpairs (`build_cosets` does the partition; empty
classes are dropped, so ncell = 1 reduces to the old single-block solve).
The same structure makes <m|eps.p|n> vanish unless m and n share a class, so
`pt_energy`, `build_response` and `build_response2` skip cross-coset pairs
and restrict their plane-wave sums, and `density_q2` restricts both of its
sums to the orbital's own class.

Measured at N = 128, one twist, gfortran -O3, 2.1 GHz Xeon:

| ncut | nbasis | setup (dense) | setup (block) | ms/sweep (dense) | ms/sweep (block) |
|---|---|---|---|---|---|
| 8 | 2109 | 64.8 s | 0.34 s | 70.2 | 35.7 |
| 10 | 4169 | ~480 s | 0.99 s | (~139) | 65.6 |
| 12 | 7153 | ~2700 s | 2.31 s | (~238) | 112.6 |

(dense ms/sweep at ncut 10 and 12 extrapolated linearly in nbasis from the
measured ncut = 8 value; measuring them directly costs a 45-minute setup each.)

The Monte Carlo speedup is a side effect worth knowing about: the dense
`zheev` returns arbitrary mixtures within numerically degenerate multiplets,
and at these twists many levels are degenerate *across* classes, so its
eigenvectors are delocalized over several classes and the sparse orbital
lists `ispar` are about twice as long as they need to be. The block solve
produces eigenvectors that are exactly confined to one class.

Correctness. The occupied subspace and the spectrum are mathematically
identical -- checked independently in numpy for N=54/ncut=6,9 and
N=128/ncut=8: max |E_dense - E_block| <= 4e-15 and
max |P_occ(dense) - P_occ(block)| <= 2e-15. In the code, PT_wtilde and Q^2
agree to every printed digit at N=54 ncut=9 and N=128 ncut=8/10/12, and a
full production-style N=54 ncut=9 run (12 x 100 blocks, 5-point kappa grid)
agrees with the dense path to 6-7 significant figures in every reported
quantity (E/N, E_c, kappa*, each grid point), the residual being roundoff.
`scripts/validate_parallel.sh` passes; the N=2 `corr_validation.in` case
reproduces its dense values exactly; an ncell > ncut edge case (many empty
classes) runs and agrees.

Assumption to keep in mind: the decomposition is valid for *this* v_ext. If
the potential is ever generalized -- anisotropic periods, extra harmonics, a
non-separable form -- `build_cosets` must be revisited, and the comment in
the source says so.

Consequence for planning: `inputs/N128_lambda010.in` now uses ncut = 12
(= 3*ncell) rather than 8. At ncut = 8 the basis error is 7.5% in PT and 16%
in Q^2 (see `RESULTS_previous_version_archive.md`), and ncut = 12 costs about
2 h/worker of Monte Carlo before the kappa grid, roughly 1100 core-hours for
27 twists x 6 seeds -- against ~3300 with the dense build.

## 6. Accuracy-test run package

`inputs/N54_lambda010_accuracy_test.in`, `scripts/run_slurm_array.sbatch`,
`scripts/collect_accuracy_test.sh`, `scripts/accuracy_report.py` and
`RUN_PLAN_accuracy_test.md`: a 27 twists × 8 seeds N=54 λ=0.10 run with the κ
grid, plus a report that tests error-bar calibration, seed independence,
twist dependence and consistency with the old numbers. See the run plan.

## 7. Other files

- `Makefile`: dropped `-ffast-math -march=native` (see review §6).
- `inputs/N54_*_representative.in`, `inputs/N128_lambda010.in`,
  `inputs/corr_validation.in`: `nkappa=7, kappa_min=0.4, kappa_max=1.6`
  added so κ* is produced by default. `N128_lambda010.in` still has
  `ncut=8`; the review recommends 12 — left for you to decide together with
  the λ(N) convention.

## Suggested first use

Re-run the N=54, λ=0.10 ensemble with 27 twists × 6 base seeds (independent
worker seeds and the κ grid) and compare `E_c(κ*)` with the parabola
prediction from the old κ=0.2 data, −2.724×10⁻⁴/0.36 ≈ −7.6×10⁻⁴ (the short
test runs scatter between −6.5 and −9.2×10⁻⁴). That run also gives the first
honest error bar for κ*.
