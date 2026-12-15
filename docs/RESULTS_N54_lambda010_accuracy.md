# Accuracy-test results: N=54, λ=0.10, 27 twists × 3 seeds (interim)

Data: 81 completed workers (seeds 101, 202, 303 × 27 twists), each with the
7-point κ grid on 0.4…1.6. Seeds 404–808 were still running when the snapshot
was taken (19 partial workers on disk), so this is the first 3/8 of the planned
ensemble — already enough to answer every question the run was designed to ask.

## Headline

| quantity | value | note |
|---|---|---|
| κ* | **1.200 ± 0.003** | quartic fit, seed jackknife |
| E_c,el-ph/N at κ* | **−8.651×10⁻⁴ ± 2.3×10⁻⁶ Ha/e** | statistical (seed SE) |
| twist-grid systematic | ≈ 2.7×10⁻⁶ | see §4; add in quadrature → ±3.6×10⁻⁶ |
| E_c/N at the old κ=0.20 | −2.7178×10⁻⁴ ± 4.8×10⁻⁷ | handover: −2.7238×10⁻⁴ ± 7.5×10⁻⁷ |
| PT_wtilde | −7.575×10⁻⁴ | E_c*/PT = 1.14 |

**The production number is 3.18× the handover value.** The handover's
−2.724×10⁻⁴ is reproduced to 0.7σ at the same κ=0.20, so nothing about the old
runs was wrong — they were simply evaluated far from the variational optimum.
κ* = 1.20, not the 0.20 that was used.

Note E_c* exceeds PT_wtilde in magnitude (ratio 1.14). That is allowed —
perturbation theory is not a bound on a variational energy difference — and it
is a sign the dressed ansatz is doing more than reproduce first-order PT.

## 1. E(κ) is not a parabola

The quadratic fit the code performs by default gives χ²/dof = 26.1/5 with a
clean S-shaped residual pattern (+3.3, −0.3, −2.1, −2.2, −1.0, +0.7, +2.2 σ).
A cubic fits (1.7/4) and a quartic fits exactly:

| fit | κ* | E_c*/N | χ²/dof |
|---|---|---|---|
| quadratic | 1.195 | −8.677×10⁻⁴ | 26.1/5 |
| cubic | 1.195 | −8.646×10⁻⁴ | 1.7/4 |
| quartic | 1.200 | −8.651×10⁻⁴ | 0.0/3 |

This is expected: det[ψ + κqρ] makes E(κ) a polynomial of degree 2N, and at
κ ≈ 1.2 the higher terms are no longer negligible. The spread between fit forms
is ≈ 3×10⁻⁶ on E_c*, comparable to the statistical error, so the fit form is
now a systematic worth controlling. The three seeds fitted separately give
κ* = 1.203, 1.195, 1.203 — the curvature is reproducible, not noise.

Recommendation: switch the Fortran's `kappa_scan_report` from a fixed parabola
to a cubic or quartic (or fit a parabola to the three grid points bracketing the
minimum only). Quote the quartic values above. This does not require re-running
anything — `kappa_scan.csv` holds the full curve.

## 2. Error bars are calibrated

Scatter over the 3 independent seeds at fixed twist, divided by the mean quoted
per-worker SE: 0.86 at κ=0.2, and 0.89 → 0.97 across the grid; 0.97 for the
per-worker E_c(κ*) jackknife. So the autocorrelation-aware block errors the code
reports are honest, slightly conservative if anything. (The old 30×200 λ=0.20
runs gave ≈1.7, i.e. under-estimated.) With only 3 seeds these ratios carry
~30% uncertainty themselves; the remaining seeds will tighten them.

Worker health across all 81: acceptance 0.527–0.619 (mean 0.567), tuned τ
2.47–3.09, ESS/N ≥ 0.99999 at κ_ph and ≥ 0.974 at the extreme grid point
κ=1.6. Reweighting is not strained anywhere on the grid.

## 3. The seeds are now independent

Scatter over the 27 twists within one seed, divided by the worker SE: **1.09**
(κ=0.2) and 0.96–1.11 for the grid and for κ*. Independent walks give ≈1. The
old shared-seed launcher gave 0.08. The per-worker seed fix does what it was
supposed to, and the 216-worker ensemble will genuinely contain 216 independent
samples.

## 4. Twist dependence is real and is now the second systematic

χ² of the 27 twist means of E_c(κ*) about the global mean: **172.7/26 = 6.6**.
The twist-to-twist sd is 1.42×10⁻⁵ (1.6% of E_c*), against a mean seed-SE per
twist mean of 1.15×10⁻⁵ — resolved, not noise. There is visible structure in
|θ|: the Γ point gives −8.44×10⁻⁴, the |θ|²=1/9 and 2/9 shells −8.64×10⁻⁴, and
the |θ|²=1/3 shell −8.71×10⁻⁴; extremes are −8.92×10⁻⁴ (twist 12) and
−8.33×10⁻⁴ (twist 2), a 3.7% span.

This contradicts the handover's conclusion that twist convergence of E_c is
essentially free — but that conclusion came from the shared-seed data, where
twists sharing a random walk could not scatter. Averaging 27 twists leaves a
residual twist-grid error of order 1.42×10⁻⁵/√27 ≈ 2.7×10⁻⁶, i.e. **comparable
to the statistical error**, and it is a systematic of the deterministic MP grid
that no number of seeds will reduce.

Recommended follow-up (cheap): rerun a few seeds on a 4³ = 64-twist grid and
compare the 27- and 64-twist averages. Until then, quote E_c* with the twist
systematic added in quadrature: **−8.65×10⁻⁴ ± 3.6×10⁻⁶ Ha/e (0.4%)**.

## 5. What this means for the project

- The λ dependence, the N=16→54 change and any 3D functional fit must all be
  redone at κ*. The κ=0.2 → κ* factor is not universal: it is
  κ_ph(2κ*−κ_ph)/κ*² only if E(κ) were quadratic (0.306 here), whereas the
  measured ratio is 0.314, and κ* itself will move with λ and N.
- For λ=0.20 and N=128, check that κ* stays inside [0.4, 1.6]. At λ=0.10 it is
  1.20, comfortably interior, but stronger coupling may push it up.
- Finishing the remaining 5 seeds is still worth it: it halves the statistical
  error and firms up the calibration ratios. It will not change κ* materially
  (the three seeds agree to 0.7%).
