# The pre-patch archive: what is usable, and one problem it exposes

Contents of the tarball: the unpatched v5 source (byte-identical to the
handover copy), its build, and four completed ensembles — 583 workers with
parseable results.

| ensemble | N | ncell | ncut | λ | workers | status |
|---|---|---|---|---|---|---|
| `N128_lambda010_T27_S6` | 128 | 4 | 8 | 0.10 | 162 = 27 tw × 6 seeds | **new — not in the handover** |
| `N54_lambda010_T27_S12` | 54 | 3 | 9 | 0.10 | 324 = 27 × 12 | the handover's headline ensemble |
| `paper_N54_lambda020_T27` | 54 | 3 | 9 | 0.20 | 81 = 27 × 3 | the handover's λ=0.20 ensemble |
| `test_parallel` | 2 | 1 | 3 | 0.10 | 16 | smoke test |

**Short answer: yes, useful — one ensemble is genuinely new, and the archive
also lets us settle the N=128 basis question. But it turns up a second
problem with the N=128 run, on top of the known κ=0.20 issue.**

## 1. The N=128 ensemble exists and is complete

The handover lists "N=128 basis convergence" under *not established*, and the
run plan treats N=128 as the next calculation. It has in fact already been
run: 27 twists × 6 seeds, all finishing cleanly, acceptance 0.568, ESS/N ≥
0.99997, ⟨w⟩ = 1.0014.

```
E_c(κ=0.20)/N = −1.432530×10⁻⁴ ± 5.07×10⁻⁷   (SE across 6 seeds)
PT_wtilde/N   = −3.946570×10⁻⁴      Q² = 0.29749      E_tot/N = −0.4226521
```

Caveats carried over from the old code: κ = 0.20 throughout (so this is ~31%
of the optimum, see §3), and the twist workers of a seed share an RNG seed.
That last diagnostic is milder here than at N=54 — the within-seed twist
scatter is 0.33 × the worker SE, against 0.08 at N=54 — but still well below
the ≈1 of independent walks, so the seed-based error above is the right one
and the effective sample size is 6, not 162.

## 2. ncut = 8 is not basis-converged at N = 128 — and that biases the result

The review flagged `ncut = 8` with `ncell = 4` as sitting at the code's own
warning threshold. I checked it directly: PT_wtilde and Q² are deterministic
functions of the orbitals, so they can be recomputed at larger basis with no
Monte Carlo. At the twist θ = (−⅓,−⅓,−⅓):

| N | ncut | nbasis | PT_wtilde/N | Q² |
|---|---|---|---|---|
| 128 | 8 | 2109 | −3.9424×10⁻⁴ | 0.29711 |
| 128 | 10 | 4169 | −4.2005×10⁻⁴ (+6.5%) | 0.34152 (+15%) |
| 128 | 12 | 7153 | −4.2389×10⁻⁴ (+0.9%) | 0.35458 (+3.8%) |
| 54 | 9 | 3071 | −7.5778×10⁻⁴ | 0.35462 |
| 54 | 11 | 5575 | −7.5844×10⁻⁴ (+0.09%) | 0.35708 (+0.69%) |

So N=54 at ncut = 9 (= 3·ncell) is converged to ~0.1% in PT and ~0.7% in Q²,
while N=128 at ncut = 8 (= 2·ncell) is off by **7.5% in PT and 16% in Q²**
relative to ncut = 12. The remaining 8→12 drift suggests ncut = 12 is good to
a few tenths of a percent.

Two consequences:

- The N=128 E_c is biased low in magnitude by roughly the PT shortfall, ~7.5%.
  A basis-corrected estimate is E_c(0.20)/N ≈ −1.4325×10⁻⁴ × (4.2389/3.9424)
  = **−1.540×10⁻⁴**, but that is a rescaling, not a measurement.
- Q² at N=128 was being reported as 0.297 when the converged value is 0.3546 —
  essentially the same as N=54's 0.3546/0.3571, which is what one expects for
  an intensive measure of the same v_ext modulation. Any functional fit that
  used Q² = 0.297 for N=128 was fitting a basis artefact, and the `#FIT` lines
  from this ensemble should not be used.

## 3. The κ correction transfers across these systems

E_c(κ=0.20)/PT_wtilde is nearly constant over the archive:

| ensemble | E_c(0.20)/PT |
|---|---|
| N=54, λ=0.10 | 0.3596 |
| N=128, λ=0.10 | 0.3630 |
| N=54, λ=0.20 | 0.3576 |

A spread of ±0.8%. Since the new N=54 λ=0.10 run measures the full curve —
E_c* = −8.6506×10⁻⁴ at κ* = 1.200, so E_c*/PT = 1.142 and
E_c*/E_c(0.20) = 3.176 — the same conversion can be applied to the archive
ensembles two ways, which agree to within 1%:

| system | via E_c ratio | via PT ratio | provisional E_c(κ*)/N |
|---|---|---|---|
| N=128, λ=0.10 (ncut=8) | −4.550×10⁻⁴ | −4.507×10⁻⁴ | ≈ −4.5×10⁻⁴ |
| N=128, λ=0.10 (basis-corrected) | — | −4.84×10⁻⁴ | ≈ −4.8×10⁻⁴ |
| N=54, λ=0.20 | −1.278×10⁻³ | −1.285×10⁻³ | ≈ −1.28×10⁻³ |

These are projections resting on the assumption that the shape of E(κ) scales
with PT across systems — supported by the constancy above, but tested at only
one point. Treat them as planning numbers, not results. The cheap test is a
κ grid on a handful of twists at each system; at N=54 λ=0.20 that costs a few
worker-hours.

## 4. Coupling drift along the N series, now with the N=128 point

At fixed λ = 0.10 the code's own dimensionless axes move substantially:

| N | ω̃ | x_ε | x_Ω | η = √N λ/ω |
|---|---|---|---|---|
| 16 | 0.640 | 10.4 | 26.6 | 0.80 |
| 54 | 0.889 | 25.3 | 37.0 | 1.47 |
| 128 | 1.237 | 43.0 | 51.4 | 2.26 |

The N=16 → 128 sequence spans weak-to-ultrastrong coupling by the code's own
labelling, so the observed E_c/N drop (−4.71 → −2.72 → −1.43 ×10⁻⁴ at κ=0.2)
mixes a finite-size effect with a coupling change. This is the λ(N) convention
question from the review, and the N=128 data make it concrete rather than
hypothetical: it has to be settled before any thermodynamic-limit fit.

## 5. What I would do with this

- **Keep** the N=128 ensemble as a validated demonstration that the system
  runs, with known cost and healthy diagnostics. Do not quote its E_c.
- **Rerun N=128 at ncut = 12**, with the κ grid and independent per-worker
  seeds. Cost measured here: setup (zheev + PT) ≈ 45 min per worker, MC ≈
  0.098 s/sweep at ncut = 8 scaling roughly linearly in nbasis → ≈ 10 h/worker
  of MC at ncut = 12, ≈ 20 h with the 7-point grid. 27 twists × 6 seeds ≈ 3300
  core-hours, about 4.5 days on 30 cores. An ncut = 10 pass is ~2.4× cheaper
  and already within 1% of ncut = 12 on PT, so it is a reasonable compromise
  if the full cost is unattractive.
- **Speedup worth implementing before that run.** `v_ext` couples
  n → n ± ncell·e_d only, so the one-body Hamiltonian is *block diagonal* over
  the ncell³ cosets of n mod ncell — the code builds and `zheev`s the full
  dense nbasis × nbasis matrix instead. I verified this numerically on a small
  case (ncut=4, ncell=2): the inter-coset elements are exactly zero and the
  block-wise eigenvalues reproduce the dense ones to 7×10⁻¹⁵, with a 62×
  saving already at nbasis = 257. The saving scales as ncell⁶, so ≈4000× at
  ncell = 4 — the 45-minute setup at ncut = 12 would become seconds, and
  ncut = 16 would become reachable. `pt_energy` gains the same way:
  ⟨m|ε·p|n⟩ vanishes unless m and n share plane waves, i.e. lie in the same
  coset, so its occupied × virtual loop can skip 63/64 of the pairs.
  Secondary: `orb_gen` builds the phase array `ph(g)` over all `nbasis` plane
  waves on every call but uses only the sparse entries per orbital (measured:
  470 of 4169, 11%, at N=128 ncut=10). Restricting the phase loop to the union
  of used indices would cut the per-sweep cost too, though the union across the
  64 occupied orbitals may be a large fraction of the basis — measure before
  bothering. The block-diagonal fix is the clear win; it attacks the setup cost
  that makes ncut = 12 unpleasant.
- **Recheck λ=0.20 at N=54** with the κ grid: its κ* may differ from 1.200,
  and with only 3 seeds its error bar is soft.
