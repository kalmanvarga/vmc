# Review of the 3D Pauli–Fierz HEG VMC handover (v5)

Scope: `HANDOVER.md`/`.tex`, `src/heg_pf_vmc_accuracy_v5.f90` (read in full), the launcher/analysis scripts, the inputs, and the raw results. The code was compiled (production flags and a `-fcheck=all` debug build), the validation script was run, and two numerical experiments were done on the N=54, λ=0.10 production input: a re-analysis of `raw_results.csv` and a κ-scan using the code's own correlated-sampling estimator.

The short version: the local-energy implementation and the correlated-sampling estimator look correct, and the sampler is sound. The problems are at the level of the protocol, and two of them change the headline numbers by large factors. In order of importance:

1. `kappa_ph = 0.20` is far from the variational optimum. At N=54, λ=0.10 the optimum is κ* ≈ 1.0 and the ansatz's own E_c there is about −6.7×10⁻⁴ Ha/e, i.e. ~2.5× the quoted −2.72×10⁻⁴. The production number is 35% of what the same wavefunction gives when κ is minimised.
2. All 27 twist workers of a given seed use the same RNG seed, so they follow almost the same random walk. The 324-worker ensemble contains 12 statistically independent runs, not 324; ~96% of the compute was spent on nearly duplicated samples.
3. The finite-size series (N = 16, 54, 128 at fixed λ = 0.10) is not a finite-size series of one physical system: with `wtilde² = ω² + Nλ²`, the dimensionless coupling axes the code itself prints (x_ε, x_Ω) change by a factor 4 across the series.

Details, evidence and suggested fixes follow.

---

## 1. κ = 0.20 is not the optimum (largest effect on results)

The dressed orbital is φ_n = ψ_n + κ q Σ_m d_nm ψ_m with d_nm the first-order PT response, so κ = 1 is the first-order perturbed state and E(κ) is, to a good approximation, a parabola with its minimum near κ ≈ 1 whenever PT is qualitatively right. E_c(κ) = bκ + cκ² then gives E_c(0.2)/E_c(κ*) = 0.36 for κ* = 1. The production input fixes `kappa_ph = 0.20`, `opt_kappa = .false.`, `nopt = 0`, and nothing in the handover says how 0.20 was chosen.

I ran the code's own estimator on the representative N=54, λ=0.10, ncut=9 input at θ = (0, −1/3, −1/3), seed 101, short statistics (nequil=300, 4 blocks × 40 steps × 2 sweeps), for six κ values. Because the walk is driven by the κ=0 wavefunction, all six runs sample the identical configurations, so the shape of the curve is much better determined than the individual error bars suggest:

| κ | E_c/N (Ha/e) | paired SE | ESS/N | ⟨w⟩ |
|---|---|---|---|---|
| 0.2 | −2.36×10⁻⁴ | 2.0×10⁻⁵ | 1.000 | 1.001 |
| 0.5 | −4.83×10⁻⁴ | 4.7×10⁻⁵ | 1.000 | 1.008 |
| 0.8 | −6.35×10⁻⁴ | 7.4×10⁻⁵ | 0.999 | 1.022 |
| 1.0 | −6.68×10⁻⁴ | 9.5×10⁻⁵ | 0.997 | 1.034 |
| 1.2 | −6.55×10⁻⁴ | 1.2×10⁻⁴ | 0.994 | 1.051 |
| 1.5 | −5.47×10⁻⁴ | 1.7×10⁻⁴ | 0.984 | 1.083 |

Weighted quadratic fit: κ* = 1.04, E_c(κ*) = −6.70×10⁻⁴ Ha/e. The PT_wtilde value printed by the code for this system is −7.57×10⁻⁴ Ha/e, so the optimised ansatz recovers ~89% of PT, whereas κ = 0.2 recovers 35% (0.36 of the optimum, exactly the parabola prediction). The production value −2.724×10⁻⁴ is 0.36 × PT to three digits, which is a further sign that the number is simply the parabola sampled at κ=0.2.

Consequences: every E_c in `results/` (both λ, both N) is an unoptimised-κ number; the λ-dependence and the N=16→54 change are contaminated because the fraction E_c(0.2)/E_c(κ*) is system-dependent; and any 3D functional fit to these values would be fitting an artefact of the input file. The ED-benchmark comment in the source (κ-ansatz captures 74% of exact E_c at λ=0.3 for N=2) presumably refers to optimised κ; the production runs do not achieve that.

Fix (cheap, and the natural use of the existing correlated-sampling machinery): evaluate several κ per configuration in `corr_measure`. The walk already runs at κ = 0; each additional κ costs one `build_slater` + one `local_energy` per measurement. Accumulate ⟨w_k E_L,k⟩/⟨w_k⟩ for a κ grid (say 0.6…1.4), fit the parabola per block, and report E_c(κ*) with a block/seed error. Alternatively turn on `opt_kappa` with a few SR iterations and then run production at the optimised κ, but the multi-κ reweighting is more robust and gives the curvature for free. Either way, κ must be re-optimised for each (N, λ, ncut).

## 2. Common seeds across twists: 324 workers ≈ 12 independent runs

`run_tabc_parallel.py` appends `seed=<seed>` identically for every twist. The electron walk depends on the twist only through smooth changes in the orbitals, so the 27 twist workers of one seed reproduce essentially the same trajectory (this is the same common-random-numbers mechanism the code deliberately exploits for the two-stage E − E_CS pairing). From `raw_results.csv`:

- Within each seed, the std of E_c across the 27 twists is 2–3×10⁻⁷, while the per-worker statistical error is 2.5–3.7×10⁻⁶: ratio ≈ 0.08 for all 12 seeds and for all 3 seeds at λ=0.20. Statistically independent twists could not scatter less than their own error bars; this is only possible if they share noise.
- Consequently the twist-averaged seed means have an error equal to a single worker's (≈3×10⁻⁶), not 3×10⁻⁶/√27, and the SE across 12 seed means (7.5×10⁻⁷) is consistent with exactly that. The quoted uncertainty is honest, but only because the seed-SE rule sidesteps the problem.
- The "twist-SE" printed as the headline by `analyze_parallel.py` (1.7×10⁻⁷ for λ=0.10) is not an uncertainty of anything; it should be removed or relabelled.

What is still valid: the *comparison* of twists within a seed benefits from the correlation, so the conclusion that E_c is twist-converged at 27 (even 8) twists is sound — in fact it is the twist dependence itself that the data show to be < 0.1%.

Fix: derive a distinct seed per (twist, seed) pair, e.g. `seed = base_seed*1000 + twist_index`, or hash both. Then the 324-worker error would have been ≈ 3×10⁻⁶/√324 ≈ 1.7×10⁻⁷ instead of 7.5×10⁻⁷ for the same CPU time. Keep a *small* common-seed sub-run if you want a very sharp twist-convergence test.

## 3. What is held fixed as N → ∞?

The code renormalises the photon with `wtilde² = ω_c² + N λ_c²` and prints Weber's axes x_ε = Nλ²/(n^{2/3} w̃), x_Ω = w̃/n^{2/3}. With λ_c fixed at 0.10 and rs = 4:

| N | w̃ | x_ε | x_Ω |
|---|---|---|---|
| 16 | 0.640 | 10.4 | 26.6 |
| 54 | 0.889 | 25.3 | 37.0 |
| 128 | 1.237 | 43.0 | 51.4 |

So the N=16 → 54 → 128 sequence moves along the coupling axes of the functional rather than converging to the thermodynamic limit of one physical point, and PT already predicts E_c/N to fall roughly like λ²/w̃ ∝ 1/√N at fixed λ. A substantial part of the "large N=16→54 finite-size change" (−4.71 → −2.73×10⁻⁴) is plausibly this coupling drift, not a finite-size effect. If the intended physical convention is λ_c² = ε²/V_c with the simulation cell as the cavity volume, then Nλ_c² (equivalently w̃) must be held fixed, i.e. λ_c(N) = λ_ref √(N_ref/N). If instead a fixed per-mode coupling is intended, that should be stated explicitly and the N-series interpreted accordingly. Either way this needs to be settled before N=128 is launched, because it determines the λ in `N128_lambda010.in`.

## 4. Statistical protocol

- The seed-SE rule (§8 of the handover) is correct and is what saves the current numbers. Keep it.
- Per-worker paired errors appear to be underestimated for the short λ=0.20 settings (30×200 blocks): the seed-to-seed scatter at fixed twist is 1.7× the reported error (only 3 seeds, so indicative). For the 60×300 settings the ratio is 0.85 (12 seeds). The code's own comments record a 2.2–2.7× underestimate before the autocorrelation correction was added; a reblocking check on `cs_block_delta` would settle whether the remaining factor is real. Treat per-worker errors as diagnostics only.
- Three seeds are too few to quote an SE with any reliability (the SE of an SE from 3 samples is ~50%). The λ=0.20 ensemble needs ≥ 8–12 seeds before its 7.5×10⁻⁶ error bar means anything; note also seed 202 differs from 101/303 by 2.2×10⁻⁵, three per-worker sigmas.
- `mean_Q2` in `summary.csv` is not a sampled observable: `density_q2` computes it analytically from the orbitals, which is why it is identical for λ=0.10 and 0.20 and across seeds. Label it as such. (It is also the ~0.354 number the old parser mislabelled.)

## 5. Ansatz-level limitations worth stating explicitly

- E_c is a difference of two variational energies of the *same* family (κ=0 is a member), so with κ optimised it is a lower bound on |E_c| for this family, but it is not variationally protected against deficiencies shared by both states. In particular: (a) the orbitals are eigenstates of p²/2 + v_ext with no Hartree/exchange field, so the density modulation (and hence Q² and the response matrix elements) is that of non-interacting electrons in v = 0.30 at rs = 4, where Hartree screening of the lattice potential is not small; (b) the Jastrow is the fixed RPA form (`nopt=0`, `opt_jas=.false.`), never optimised for this inhomogeneous system; (c) the photon dressing is a single, fixed PT shape (one response vector, `nwin=1`, no second-order `resp2` in production, no q-dependent Jastrow). Items (a) and (b) shift both E and E_CS and mostly cancel; item (c) is what bounds how much of the true E_c the ansatz can recover (the code's own N=2 ED benchmark says ~74% at λ=0.3 even at optimal κ). A functional fitted to these numbers is a fit to the ansatz, and the paper should say so; a cheap improvement is `nwin > 1` (window-resolved response) or at least a self-consistent Hartree orbital Hamiltonian.
- η = √N λ/ω = 1.47 at N=54, λ=0.10, which the code labels "ultrastrong"; the PT-shaped response is being used outside the regime where PT is guaranteed. The κ-scan above shows PT is still qualitatively right here (89% recovered), but this should be re-checked at λ=0.20 and at N=128 where η is larger.
- At finite twist both E and E_CS are evaluated with qbar = 0 (the coherent displacement is disabled whenever κ ≠ 0). This is a consistent pairing and removes the O(mHa) toroidal term from the difference, but it means E_CS is not the optimal product state at that twist. Since E_c is twist-independent to <0.1%, this is fine in practice; it should just be stated.

## 6. Code correctness (Fortran)

Checked in detail and found consistent: the kinetic/paramagnetic/diamagnetic decomposition of (p + λ ε q)²/2 with the −i A·∇ sign; the complex drift (Re ∇lnΨ) and Sherman–Morrison update; the photon local energy with the determinant's q-dependence (`dqL`, `d2qL` via Tr(D⁻¹D′) and Tr((D⁻¹D′)²), correct for a determinant linear in q); the exact Gaussian heat bath at κ = 0 and the independence-Metropolis move at κ ≠ 0; the reweighting w = |D_κ/D_0|² and the ratio estimator; the Ewald constants (background, self and Madelung terms sum to the standard expression); the Jastrow cusp re-solve after truncation; the Monkhorst–Pack grid. The `-fcheck=all` build runs the validation inputs without any bounds or argument errors.

Points to fix or tidy:

- `Makefile`: `-O3 -march=native -ffast-math`. `-ffast-math` licenses reassociation and disables NaN/inf checks; it can perturb `erfc`, `exp`, the `anint` minimum image and the pivoting tests, and it breaks bit-reproducibility across compilers. `-march=native` produces binaries that crash on a heterogeneous cluster. Recommend `-O2` (or `-O3` without fast-math) and no `-march=native` for production; compare E_c from both builds once.
- The truncated RPA Jastrow u_t = u − u(r_c) − (r − r_c)u′(r_c) has a discontinuous second derivative at r_c = L/2, so E_L has a step whenever a pair crosses r_c. Harmless for the mean, adds variance. A (1 − r/r_c)³-type smoothing of the raw u would remove it.
- `read_input`: the comment says the default τ is 0.3 rs² but the code uses 0.03 rs²; the auto-tuner makes this moot (it ends at τ ≈ 2.8 for N=54), but fix the comment.
- The namelist written by the launcher contains `seed`, `ntwist`, `twist_mode` twice; gfortran takes the last value, but repeated objects in namelist input are processor-dependent. `replace_or_add()` exists in the script for exactly this and is never called — use it.
- `parse_log()` relies on the correlated-sampling `E_c,el-ph /N =` line appearing after the PT line (`E_c,el-ph /N (PT) =`). It works today because the PT line has `(PT)` before `=`; a dedicated machine-readable line (the `#FIT` line already exists — parse that instead) would be safer.
- `validate_parallel.sh` only asserts that >2 distinct E_c values appear; it would not catch the common-seed problem of §2. Add a check that the within-seed twist scatter is not ≪ the reported error.
- Dead code / unused: `sum_c1`, `sum_c2`, `cs_bl0`, `dummy_init`, `epara = epara + gent*(-0.0)`, `ix = 0` in `density_q2`, `nph_of`, ~20 `-Wcompare-reals` (`kappa_ph /= 0.0_dp` etc. are intentional, fine). Cosmetic.
- Fixed-size `cs_bl(20000)`, `cs_block_delta(20000)`: fine for present use, but `cs_nb = min(cs_nb+1, 20000)` silently overwrites the last slot instead of erroring.
- The xorshift64 generator with a multiplicative seed scramble is adequate; seeds 101, 202, … are fine. If you adopt per-(twist,seed) seeds, use the scramble (it already exists) rather than adjacent integers.

## 7. N = 128 plan

- `ncut = 8` with `ncell = 4` is exactly at the code's own hard warning threshold (`ncut < 2·ncell` warns) and well below its recommendation `ncut ≥ 3·ncell = 12`. N=54 production used ncut = 9 = 3·ncell. An N=128 first pass at ncut = 8 will not be comparable to the N=54 data; ncut = 12 (nbasis ≈ 7200, `zheev` once per twist, sparse orbitals) is affordable and should be the baseline, with ncut = 10 as the convergence check.
- Cost: the short N=54 run took ≈0.26 s per sweep-equivalent on this machine (including the correlated measurement). Per-sweep cost scales roughly as N²·(nbasis) for the orbital part, so N=128 at ncut=12 is plausibly 5–8× slower per sweep; with the current 111 000 sweeps per worker that is of order 1–2 CPU-days per worker. Fix §1 and §2 first — with independent seeds and E_c at κ*, far fewer workers are needed for the same precision.
- Decide the λ(N) convention (§3) before launching.

## 8. Recommended order of work

1. Implement multi-κ reweighting in `corr_measure` (or run `opt_kappa`), re-derive E_c(κ*) for the existing N=54 λ=0.10 and 0.20 configurations. This can reuse the current inputs; it needs new runs but not new physics.
2. Change the launcher to unique seeds per worker; drop the twist-SE headline in `analyze_parallel.py`; strengthen `validate_parallel.sh`.
3. Fix the compiler flags.
4. Decide λ(N) (fixed Nλ² vs fixed λ) and redo the N=16/54 finite-size screen under that convention with κ optimised.
5. Then N=128 at ncut = 12 with ncut = 10 as a check.

The κ-scan inputs and full `run.out` files used in §1 are in the accompanying `kappa_scan_N54_lambda010.tgz`; the base input is the representative N=54 λ=0.10 file with `nequil=300, nblocks=4, nsteps=40, ndecorr=2` and only `kappa_ph` varied.
