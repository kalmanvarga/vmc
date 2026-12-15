# N=32 vs N=54 parameter sweep: what it shows

Data: `N32_sweep_results.csv` (2098 runs), `N54_sweep_results.csv` (2340 runs),
`N32_vs_N54_comparison.csv` (2098 paired rows). Grid: 13 rs (2.0–8.0) × 6
λ_ref (0–0.05) × 15 ω_c (0.331–4.963) × {8, 27} twists, 3 seeds each,
κ_ph = 1.0 throughout, v_ext scaled with density (v ∝ ω_pl ∝ rs^−3/2), and
λ_N = λ_ref·√(54/N) so that **Nλ² is held fixed** — the convention the review
asked to settle. `val` in the comparison file is the *total* E_c (= ec × N).

## 1. The headline number is an artefact of the λ = 0 rows

The "mean 2.256 difference" is the median signed `pct_diff` over all 2098 rows
**including the 363 rows at λ_ref = 0**, where E_c is identically zero and the
runs return 10⁻¹⁵. Percentages of zero are meaningless, and they also account
for 353 of the 1346 `DISAGREE` flags. Dropping them:

| subset | median signed pct_diff |
|---|---|
| all rows (the quoted number) | −2.26% |
| λ_ref > 0 (1735 rows) | −0.06% |
| λ_ref > 0 and <5% relative error on both (1568 rows) | −0.51% |

Worth keeping, though: those λ = 0 runs are a real check on the code. E_c comes
out at |E_c| ≤ 1.1×10⁻¹⁴ Ha/electron where it must vanish exactly, across 363
parameter points.

The `DISAGREE`/`AGREE` labels are not very informative either. With 3 seeds the
quoted SEs are ~1% (N=32) and ~0.4% (N=54) of E_c, so a genuine 2% finite-size
effect registers as a 5σ "disagreement" at nearly every point. The flag is
measuring statistical resolution, not physical agreement.

## 2. The real result: total E_c is N-independent to ~0.1% in the median

With Nλ² fixed, the ratio of per-electron values across the two sizes is

```
median [ (E_c/N)_32 / (E_c/N)_54 ] = 1.6886      vs   54/32 = 1.6875 exactly
```

i.e. the **total** E_c agrees between N = 32 and N = 54 to 0.06% in the median.
So in this convention E_c/N ∝ 1/N.

## 3. But the residual has clean structure — it is not noise

The departure from exact 1/N scaling runs monotonically with ω_c, from −6.3% at
the softest mode to +2.7% at the stiffest, crossing zero near ω_c ≈ 1.3:

| ω_c | 0.33 | 0.66 | 0.99 | 1.32 | 1.65 | 2.32 | 2.98 | 3.97 | 4.96 |
|---|---|---|---|---|---|---|---|---|---|
| deviation (27 tw) | −6.3% | −2.7% | −0.9% | +0.2% | +0.9% | +1.9% | +2.6% | +2.6% | +2.7% |

The same effect sorted by the dimensionless coupling η = √(Nλ²)/ω_c — which is
N-independent by construction here, a nice feature of the scaling — gives −5.1%
in the strong corner (η > 0.5) and +2.0% in the weak corner (η < 0.1); sorted by
density it runs +16% at rs = 2 to −6% at rs = 8. All three are projections of
the same trend: finite-size effects are largest when the mode is soft and near
resonance with the plasmon, and settle to a small constant offset when ω_c ≫ ω_pl.

So the honest summary is not "they agree to 2%" but "total E_c is size-independent
to ~0.1% on average, with a systematic ±3–6% residual that is a smooth function of
ω_c/ω_pl". That residual is the finite-size signal worth modelling.

## 4. Twist convergence is not finished, and it matters at this level

8 and 27 twists differ systematically by 1–1.5 percentage points, in the same
direction across the whole ω_c range (e.g. +3.96% vs +2.69% at ω_c = 4.96,
−7.5% vs −6.3% at ω_c = 0.33). That is comparable to the residual being measured.
The 27-twist numbers are not converged either — the earlier accuracy run already
showed a resolvable twist dependence at N = 54 (χ²/dof = 6.6) with a residual
grid error of ~2.7×10⁻⁶ on E_c. Before quoting the ±3% residual as physics, run a
4³ = 64-twist check on a few representative (rs, ω_c, λ) points and see whether
the 27-twist curve moves again.

## 5. Two caveats on the setup

**κ is fixed at 1.0 with no grid.** The accuracy run measured κ* = 1.200 ± 0.003
at N = 54, rs = 4, λ = 0.1, ω_c = 0.5. Running at κ = 1 when κ* = 1.2 recovers
κ(2κ*−κ)/κ*² = 97.2% of |E_c| — a 2.8% underestimate, the same size as the
residual in §3. The saving grace is that η is N-independent in this scaling, so
κ* should be nearly the same at both sizes and most of the bias cancels in the
*ratio*. It does not cancel in the absolute values. The strong corner
(ω_c = 0.33, λ_ref = 0.05, η = 1.11) is where κ* is most likely to depart from 1;
a 7-point κ grid on a handful of points there would settle it cheaply, and the
patched code reports κ* directly.

**242 of the N=32 runs are missing**, and they are not scattered: three ω_c
columns account for most of them — om_index 36 (ω_c = 1.324), 81 (ω_c = 2.978)
and 117 (ω_c = 4.301), 78 points each. om_index 36 is exactly where the deviation
curve crosses zero, so the least-covered column is the most interesting one.
Finishing those three columns is the obvious next step.

## 6. The question this raises about the functional

E_c/N ∝ 1/N means the correlation energy is **not extensive**: a single cavity
mode correlates a fixed total amount of energy no matter how many electrons share
it, so E_c/N → 0 in the thermodynamic limit. The archive data point the same way
under the other convention — at fixed λ the total ran −7.5, −14.7, −18.3 ×10⁻³ Ha
for N = 16, 54, 128, growing sublinearly and flattening.

This bears directly on the stated goal of fitting a 3D density-functional form. A
density functional is an intensive object delivering an extensive energy; fitting
one to an E_c/N that vanishes as 1/N conflates finite-size scaling with a
functional dependence on density and coupling. Three ways out, and the data cannot
choose between them:

- The target really is a **finite cavity with a finite electron number**, in which
  case N is a physical parameter and the 1/N behaviour is the answer, not an
  artefact — but then the extrapolation to the thermodynamic limit should be
  dropped from the plan and the N-dependence quoted explicitly.
- The **mode count should scale with volume** (a mode density, not one mode), which
  would restore extensivity and is what a bulk functional implicitly assumes. That
  is a model change, not a convergence study.
- Fit the functional to the **total** E_c with N as an explicit argument, and state
  its finite-size domain of validity.

Worth settling before more grid points are spent, since it determines what the
sweep is measuring.

## 7. Suggested next steps

1. Re-run the comparison excluding λ_ref = 0 and replacing the AGREE/DISAGREE flag
   with the deviation-from-1/N quantity in §2 — the current summary statistic hides
   the result.
2. Finish the three missing N=32 ω_c columns (om_index 36, 81, 117).
3. A 64-twist spot check at ~6 representative points to bound the twist systematic.
4. A κ grid at the strong corner (ω_c = 0.33, λ_ref = 0.05) to confirm κ* ≈ 1 there.
5. Decide the extensivity question in §6.
