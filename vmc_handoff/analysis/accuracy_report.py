#!/usr/bin/env python3
"""Accuracy tests on a twist x seed ensemble with a kappa grid.

Usage: accuracy_report.py OUTDIR   (expects raw_results.csv and kappa_scan.csv)

Tests
 1. Headline: E_c(kappa*) and kappa* with the standard error across base seeds,
    two ways -- (a) mean of per-worker fits, (b) one fit to the seed-pooled
    E_c(kappa) curve (jackknife over seeds).  They should agree; (b) is the
    number to quote because it fits the parabola to the best-determined curve.
 2. Error-bar calibration: for each kappa, scatter of the workers of one
    twist (independent seeds) divided by their quoted SE.  Should be ~1;
    >1 means the block/autocorrelation error is too small.
 3. Seed independence: within one seed, scatter across twists / worker SE.
    ~1 for independent walks; << 1 is the common-random-numbers signature.
 4. Twist dependence: chi^2 of the twist means (over seeds) around the
    global mean, with the seed-SE of each twist mean.  chi^2/dof ~ 1 means no
    resolvable twist dependence at this precision.
 5. Consistency with the old fixed-kappa production number and with PT.
"""
import csv, math, sys
from collections import defaultdict
from pathlib import Path

OLD_EC_02 = (-2.7238295e-4, 7.495e-7)   # handover N=54 lambda=0.10, kappa=0.2


def mean(x): return sum(x) / len(x)
def sd(x):
    if len(x) < 2: return math.nan
    m = mean(x); return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))
def se(x): return sd(x) / math.sqrt(len(x)) if len(x) >= 2 else math.nan
def f(s):
    try: return float(s)
    except (TypeError, ValueError): return math.nan


def fit_parab(ks, ys, ws=None):
    ws = ws or [1.0] * len(ks)
    a11 = sum(w * k ** 2 for k, w in zip(ks, ws)); a12 = sum(w * k ** 3 for k, w in zip(ks, ws))
    a22 = sum(w * k ** 4 for k, w in zip(ks, ws))
    r1 = sum(w * k * y for k, y, w in zip(ks, ys, ws)); r2 = sum(w * k * k * y for k, y, w in zip(ks, ys, ws))
    det = a11 * a22 - a12 * a12
    b = (a22 * r1 - a12 * r2) / det; c = (-a12 * r1 + a11 * r2) / det
    if c <= 0: return b, c, math.nan, math.nan
    return b, c, -b / (2 * c), -b * b / (4 * c)


def main():
    out = Path(sys.argv[1])
    rows = [r for r in csv.DictReader((out / 'raw_results.csv').open())
            if r['status'] in ('DONE', 'SKIP') and r['ec_per_electron']]
    for r in rows:
        r['twist'] = int(r['twist']); r['seed'] = int(r['seed'])
    scan = [r for r in csv.DictReader((out / 'kappa_scan.csv').open())]
    for r in scan:
        r['twist'] = int(r['twist']); r['seed'] = int(r['seed']); r['kappa'] = round(float(r['kappa']), 6)
    seeds = sorted({r['seed'] for r in rows}); twists = sorted({r['twist'] for r in rows})
    kappas = sorted({r['kappa'] for r in scan})
    print(f'# {len(rows)} workers, {len(twists)} twists, {len(seeds)} base seeds, {len(kappas)} kappa grid points')
    if len(seeds) < 3:
        print('# WARNING: fewer than 3 seeds -- seed-based errors are meaningless')

    # ---- 1. headline ------------------------------------------------------
    print('\n# 1. E_c(kappa*) and kappa*')
    byseed = defaultdict(list); byseed_k = defaultdict(list)
    for r in rows:
        if not math.isnan(f(r['ec_opt'])):
            byseed[r['seed']].append(f(r['ec_opt'])); byseed_k[r['seed']].append(f(r['kappa_opt']))
    if byseed:
        sm = [mean(byseed[s]) for s in seeds if s in byseed]; km = [mean(byseed_k[s]) for s in seeds if s in byseed_k]
        print(f'#  (a) mean of per-worker fits:   E_c* = {mean(sm):+.6e} +/- {se(sm):.2e}   kappa* = {mean(km):.4f} +/- {se(km):.4f}')
    # pooled curve: per seed, mean over twists at each kappa; then across seeds
    curve = {k: {} for k in kappas}
    for r in scan:
        curve[r['kappa']].setdefault(r['seed'], []).append(f(r['ec_per_electron']))
    permean = {k: {s: mean(v) for s, v in curve[k].items()} for k in kappas}   # seed -> mean over twists
    pooled = {k: list(permean[k].values()) for k in kappas}
    ks = kappas; ys = [mean(pooled[k]) for k in ks]; es = [se(pooled[k]) for k in ks]
    ws = [1 / e ** 2 if e and not math.isnan(e) and e > 0 else 1.0 for e in es]
    b, c, kst, est = fit_parab(ks, ys, ws)
    # jackknife over seeds
    th = []
    for s in seeds:
        yj = [mean([v for ss, v in permean[k].items() if ss != s]) for k in ks]
        th.append(fit_parab(ks, yj, ws)[2:])
    n = len(seeds)
    kj = [t[0] for t in th]; ej = [t[1] for t in th]
    sek = math.sqrt((n - 1) / n * sum((v - mean(kj)) ** 2 for v in kj)) if n > 1 else math.nan
    see = math.sqrt((n - 1) / n * sum((v - mean(ej)) ** 2 for v in ej)) if n > 1 else math.nan
    print(f'#  (b) fit to seed-pooled curve:  E_c* = {est:+.6e} +/- {see:.2e}   kappa* = {kst:.4f} +/- {sek:.4f}   <-- quote')
    print('#      kappa      E_c(kappa)        seed-SE     resid/SE')
    for k, y, e in zip(ks, ys, es):
        res = (y - (b * k + c * k * k)) / e if e > 0 else math.nan
        print(f'#    {k:7.3f}  {y:+.6e}  {e:.2e}  {res:+6.2f}')
    chi2 = sum(((y - (b * k + c * k * k)) / e) ** 2 for k, y, e in zip(ks, ys, es) if e > 0)
    print(f'#    parabola chi^2/dof = {chi2:.2f}/{len(ks) - 2}   (>> 1 would mean E(kappa) is not quadratic at this precision)')

    # ---- 2. error-bar calibration ---------------------------------------
    print('\n# 2. Error-bar calibration: sd over seeds (fixed twist) / mean quoted worker SE')
    def calib(vals_by_twist, ses):
        ratios = [sd(v) / mean(ses) for v in vals_by_twist.values() if len(v) >= 3]
        return mean(ratios) if ratios else math.nan, len(ratios)
    bt = defaultdict(list); s_all = []
    for r in rows:
        bt[r['twist']].append(f(r['ec_per_electron'])); s_all.append(f(r['ec_se']))
    rr, nt = calib(bt, s_all)
    print(f'#    kappa_ph (input)   : {rr:5.2f}   ({nt} twists)')
    for k in ks:
        bt = defaultdict(list); s_all = []
        for r in scan:
            if r['kappa'] == k:
                bt[r['twist']].append(f(r['ec_per_electron'])); s_all.append(f(r['ec_se']))
        rr, nt = calib(bt, s_all)
        print(f'#    kappa = {k:5.2f}       : {rr:5.2f}')
    bt = defaultdict(list); s_all = []
    for r in rows:
        if not math.isnan(f(r['ec_opt'])):
            bt[r['twist']].append(f(r['ec_opt'])); s_all.append(f(r['ec_opt_se']))
    rr, nt = calib(bt, s_all)
    print(f'#    E_c(kappa*) jackknife: {rr:5.2f}')
    print('#    (1.0 = calibrated; the old 30x200 lambda=0.20 runs gave ~1.7)')

    # ---- 3. seed independence --------------------------------------------
    print('\n# 3. Seed independence: sd over twists (fixed seed) / mean worker SE')
    bs = defaultdict(list); s_all = [f(r['ec_se']) for r in rows]
    for r in rows: bs[r['seed']].append(f(r['ec_per_electron']))
    rat = [sd(v) / mean(s_all) for v in bs.values() if len(v) >= 3]
    if rat:
        print(f'#    {mean(rat):5.2f}   (old shared-seed launcher: 0.08; independent walks: ~1 plus any real twist dependence)')

    # ---- 4. twist dependence ---------------------------------------------
    print('\n# 4. Twist dependence of E_c(kappa*): chi^2 of twist means around the global mean')
    bt = defaultdict(list)
    for r in rows:
        if not math.isnan(f(r['ec_opt'])): bt[r['twist']].append(f(r['ec_opt']))
    tm = {t: (mean(v), se(v)) for t, v in bt.items() if len(v) >= 2}
    if tm:
        g = mean([m for m, _ in tm.values()])
        chi2 = sum(((m - g) / e) ** 2 for m, e in tm.values() if e > 0)
        print(f'#    chi^2/dof = {chi2:.1f}/{len(tm) - 1};  twist-mean sd = {sd([m for m, _ in tm.values()]):.2e}, '
              f'mean seed-SE of a twist mean = {mean([e for _, e in tm.values()]):.2e}')
        print(f'#    max |twist mean - global| / global = {max(abs(m - g) for m, _ in tm.values()) / abs(g) * 100:.2f} %')

    # ---- 5. consistency ---------------------------------------------------
    print('\n# 5. Consistency checks')
    ec02 = [mean([f(r['ec_per_electron']) for r in rows if r['seed'] == s]) for s in seeds]
    m02, e02 = mean(ec02), se(ec02)
    kph = 0.2
    if not math.isnan(kst):
        pred = est * kph * (2 * kst - kph) / kst ** 2
        print(f'#    E_c(kappa_ph=0.2) this run   = {m02:+.6e} +/- {e02:.2e}')
        print(f'#    parabola prediction from fit = {pred:+.6e}')
    print(f'#    handover production value    = {OLD_EC_02[0]:+.6e} +/- {OLD_EC_02[1]:.2e}   '
          f'(pull = {(m02 - OLD_EC_02[0]) / math.hypot(e02, OLD_EC_02[1]) if e02 > 0 else math.nan:+.1f} sigma)')
    pt = [f(r['ec_pt']) for r in rows if not math.isnan(f(r['ec_pt']))]
    if pt and not math.isnan(est):
        print(f'#    PT_wtilde (twist-averaged)    = {mean(pt):+.6e};   E_c*/PT = {est / mean(pt):.3f}')


if __name__ == '__main__':
    main()
