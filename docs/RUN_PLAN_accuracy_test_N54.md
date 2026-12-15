# Accuracy test run: N=54, λ=0.10, 27 twists × 8 seeds, κ grid

Purpose: first production-scale run of the patched code. It answers four
questions at once: what E_c(κ*) and κ* are with an honest error bar; whether
the per-worker error bars are calibrated; whether the new per-worker seeds
give statistically independent twists; and whether any twist dependence of
E_c is resolvable at this precision.

## Files

| file | role |
|---|---|
| `inputs/N54_lambda010_accuracy_test.in` | worker template: production system (ncut=9, nequil=3000, ndecorr=6), 40 blocks × 200 steps, `nkappa=7` on 0.4…1.6 |
| `scripts/run_slurm_array.sbatch` | SLURM job array, 8 tasks × 32 cores, each runs 27 of the 216 workers via `--shard` |
| `scripts/collect_accuracy_test.sh` | after the array: merges the shards (resume mode), runs the analyzer and the accuracy report |
| `scripts/accuracy_report.py` | the five tests listed below |

## Cost

Per worker: 51 000 sweeps + 8 000 measurements × 8 local energies (κ_ph + 7
grid points). Measured on a 2.1 GHz Xeon: 0.19 s/sweep, 0.14 s per local
energy → ≈ 5.2 h per worker, ≈ 1100 core-hours for all 216. With 8 × 32
cores each task runs a single wave of 27 workers, so wall time ≈ one worker.
Set `#SBATCH --time` with margin for your nodes; a worker killed by the time
limit is simply re-run by `collect_accuracy_test.sh` (resume skips finished
ones).

Memory per worker is small (the ncut=9 basis is 3071 plane waves; the
dense `zheev` is done once at start-up).

## Launch

```bash
make FC=gfortran                       # or your compiler; no -ffast-math
./scripts/validate_parallel.sh         # 1 s smoke test of the whole chain
sbatch scripts/run_slurm_array.sbatch  # 216 workers
# ... when all array tasks are done:
./scripts/collect_accuracy_test.sh     # -> results/N54_lambda010_accuracy_T27_S8/{summary,accuracy_report}.txt
```

Override with environment variables if needed, e.g.
`SEEDS=101,202,303,404 sbatch --array=0-3 scripts/run_slurm_array.sbatch`
for a half-size first pass (`--shard` uses `SLURM_ARRAY_TASK_COUNT`, so the
array size can be anything). Without SLURM: run
`python3 scripts/run_tabc_parallel.py --input inputs/N54_lambda010_accuracy_test.in --exe ./heg_pf_vmc_accuracy_v5 --ntwist 27 --seeds 101,...,808 --jobs <cores> --outdir results/N54_lambda010_accuracy_T27_S8`
on one big node, then the analyzer and `accuracy_report.py` on the outdir.

## What the report tests and what to expect

1. **E_c(κ*) and κ*.** Two estimates: (a) the mean over seeds of the
   per-worker fits, and (b) one parabola fit to the seed-pooled E_c(κ) curve
   with a jackknife over seeds. Quote (b): per-worker fits of −b²/4c are
   biased by noise at low statistics (visible on the N=2 smoke test), the
   pooled curve is not. The two should agree within errors here. Expected:
   κ* ≈ 1.0–1.1, E_c* ≈ −(6.5–7.6)×10⁻⁴ Ha/e with SE ≈ 1×10⁻⁶ (≈0.15%).
   The parabola χ²/dof tells you whether the quadratic form is adequate at
   this precision (the short tests say yes).
2. **Error-bar calibration.** For each κ: scatter over the 8 seeds at fixed
   twist ÷ mean quoted worker SE. 1.0 means the autocorrelation-corrected
   block error is right; the old λ=0.20 30×200 runs gave ≈1.7. If it comes
   out well above 1, quote seed-based errors only (which the analyzer already
   does) and consider longer blocks.
3. **Seed independence.** Scatter over the 27 twists at fixed seed ÷ worker
   SE. The old shared-seed launcher gave 0.08; independent walks give ≈1
   (plus any real twist dependence).
4. **Twist dependence of E_c(κ*).** χ² of the 27 twist means (each ± its
   seed-SE) about the global mean. χ²/dof ≈ 1 means the twist dependence is
   below the ~10⁻⁵ per-twist resolution; the old data suggested < 0.1%.
5. **Consistency.** E_c(κ=0.2) from this run vs the handover value
   −2.7238×10⁻⁴ ± 7.5×10⁻⁷ (the same system, so the pull should be within a
   few σ), vs the parabola prediction from the fit, and E_c*/PT_wtilde
   (short tests: ≈0.89).

## After this run

If tests 2–4 pass, the same launcher settings are production-ready for
λ=0.20 (re-check that κ* is inside the grid; move the grid if the warning
appears) and for N=128 once `ncut` and the λ(N) convention are decided (see
the review). Send back `raw_results.csv`, `kappa_scan.csv`, `summary.txt`
and `accuracy_report.txt`; the per-worker `run.out` files are only needed if
something looks off.
