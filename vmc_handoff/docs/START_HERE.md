# Start here — 3D Pauli–Fierz HEG VMC, state as of 15 Sep 2026

Orientation for someone joining this project. Everything referenced below is a
document in this Claude project.

## What the project computes

The electron–photon correlation energy per electron, E_c,el-ph/N, for a **3D**
electron gas in a cavity (Pauli–Fierz Hamiltonian, velocity gauge) with a
periodic external potential and Coulomb interactions, by variational Monte
Carlo. The goal is controlled statistical, twist, basis and finite-size
convergence before fitting a 3D density-functional form. The Weber et al.
parametrization is **2D** — useful as a functional form, not as a numerical
target.

## Read in this order

1. `claude/REVIEW_vmc_handover_2026-09-15.md` — review of the code and the
   method as handed over. Three findings change results materially:
   - the production runs used `kappa_ph = 0.20`, far from the variational
     optimum κ* ≈ 1.0, so the published E_c values are ~36% of what the same
     wavefunction gives when κ is minimised;
   - all 27 twist workers of a seed shared one RNG seed, so the 324-worker
     ensemble held 12 independent samples, not 324;
   - the N = 16/54/128 series at fixed λ = 0.10 moves along the coupling axes
     (Nλ² changes), so it is not a clean finite-size series.
   Plus code-level items: compiler flags, a Jastrow C² discontinuity at the
   cutoff, script fragilities.
2. `claude/PATCH_NOTES_multikappa_seeds_2026-09-15.md` — what was changed in
   response: a multi-κ correlated estimator that returns E_c(κ*) from one run,
   unique per-worker RNG seeds, a start-up fix in the correlated-sampling path,
   and reworked analysis scripts.
3. `claude/RUN_PLAN_accuracy_test_N54.md` — the run now in progress: N = 54,
   λ = 0.10, 27 twists × 8 seeds with the κ grid, and the five accuracy tests
   its report performs.

## The code

Under `claude/code/` in this project:

| file | role |
|---|---|
| `heg_pf_vmc_accuracy_v5.f90` | the patched Fortran VMC program (drop-in replacement for `src/` in the handover tree) |
| `run_tabc_parallel.py` | launcher: twists × seeds as independent processes, unique seed per worker |
| `analyze_parallel.py` | ensemble summary; headline error is the SE across base seeds |
| `accuracy_report.py` | the five accuracy tests on a finished ensemble |
| `check_parallel_env.sh` | diagnoses why a run is not using all cores |
| `collect_accuracy_test.sh`, `run_slurm_array.sbatch` | collection and SLURM job array |
| `N54_lambda010_accuracy_test.in` | worker template for the run in progress |
| `v5_multikappa_seeds.patch` | the whole change as a diff against the 15 Sep handover tree |

Build and smoke test:

```bash
gfortran -O3 -std=f2008 -o heg_pf_vmc_accuracy_v5 heg_pf_vmc_accuracy_v5.f90 -llapack -lblas
./scripts/validate_parallel.sh
```

No `-ffast-math` and no `-march=native`: the first perturbs `erfc`/`exp`/`anint`
and the pivot tests and breaks bit-reproducibility, the second breaks binaries
on heterogeneous nodes.

Launching the ensemble: see the run plan. One trap worth repeating — do not
pass `--jobs $(nproc)`, because GNU `nproc` returns
min(CPUs, `OMP_NUM_THREADS`) and this run needs `OMP_NUM_THREADS=1`, so it
evaluates to 1 and everything runs serially. Omit `--jobs` or use
`$(nproc --all)`; the launcher prints the number it actually uses.

## Open decisions

- `ncut` for N = 128. The supplied input has `ncut = 8`, below the code's own
  `ncut ≥ 3·ncell = 12` guidance; N = 54 production used 9 = 3·ncell.
- Whether λ or Nλ² (equivalently the renormalised ω̃) is held fixed along the
  N series. This determines the λ in the N = 128 input and how the existing
  N = 16 → 54 change should be read.
- Ansatz limits, once the above are settled: orbitals are eigenstates of
  p²/2 + v_ext with no Hartree/exchange field, the Jastrow is the fixed RPA
  form (never optimised here), and the photon dressing is a single fixed
  PT-shaped response. A functional fitted to these numbers is a fit to the
  ansatz, and should be described that way.
