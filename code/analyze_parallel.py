#!/usr/bin/env python3
"""Summarise a TABC x seed ensemble produced by run_tabc_parallel.py.

Headline uncertainty = standard error across INDEPENDENT base seeds
(each seed first averaged over its twists).  The scatter of twist means is
printed only as a twist-convergence diagnostic: it is NOT an error bar, and
with shared seeds it is artificially small.

If the workers ran a kappa grid (nkappa > 0), the same is done for
E_c(kappa*) and kappa*, which are the numbers to quote.
"""
import argparse, csv, math
from collections import defaultdict


def mean(xs): return sum(xs) / len(xs)


def sd(xs):
    if len(xs) < 2: return math.nan
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def se(xs):
    return sd(xs) / math.sqrt(len(xs)) if len(xs) >= 2 else math.nan


def fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return math.nan


def seed_report(label, rows, key, sekey=None):
    byseed = defaultdict(list); bytw = defaultdict(list)
    for r in rows:
        v = fnum(r.get(key))
        if math.isnan(v): continue
        byseed[r['seed']].append(v); bytw[r['twist']].append(v)
    if not byseed:
        return None
    seed_means = [mean(byseed[s]) for s in sorted(byseed)]
    print(f'# ---- {label} ----')
    print(f'#   workers            = {sum(len(v) for v in byseed.values())}')
    print(f'#   base seeds         = {len(seed_means)}')
    print(f'#   completed twists   = {len(bytw)}')
    print(f'#   MEAN               = {mean(seed_means):+.10e}')
    print(f'#   SE (across seeds)  = {se(seed_means):.3e}   <-- quote this')
    if len(seed_means) < 6:
        print(f'#   WARNING: only {len(seed_means)} seeds; the SE itself is uncertain by ~{100/math.sqrt(2*(len(seed_means)-1)):.0f}%')
    twist_means = [mean(bytw[t]) for t in sorted(bytw)]
    print(f'#   twist-mean scatter = {sd(twist_means):.3e}  (diagnostic only: twist dependence, not an error)')
    if sekey:
        wse = [fnum(r.get(sekey)) for r in rows if not math.isnan(fnum(r.get(sekey)))]
        if wse:
            print(f'#   mean worker SE     = {mean(wse):.3e}')
            # common-seed diagnostic: within one seed, twists should scatter
            # by at least their own statistical error
            ratios = []
            for s, vals in byseed.items():
                if len(vals) >= 3:
                    ratios.append(sd(vals) / mean(wse))
            if ratios:
                r = mean(ratios)
                print(f'#   within-seed twist sd / worker SE = {r:.2f}')
                if r < 0.5:
                    print('#   WARNING: twists sharing a seed are strongly correlated (common random numbers);')
                    print('#            effective independent samples ~ number of seeds, not number of workers.')
    for s in sorted(byseed):
        print(f'#   seed {s:8d}: mean={mean(byseed[s]):+.10e}  n={len(byseed[s])}')
    return mean(seed_means), se(seed_means)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv')
    args = ap.parse_args()
    rows = []
    with open(args.csv, newline='') as f:
        for r in csv.DictReader(f):
            if r['status'] not in ('DONE', 'SKIP') or not r['ec_per_electron']:
                continue
            r['twist'] = int(r['twist']); r['seed'] = int(r['seed'])
            rows.append(r)
    if not rows:
        raise SystemExit('no completed workers')
    print('# per-twist table (mean over seeds)')
    bytw = defaultdict(list)
    for r in rows: bytw[r['twist']].append(fnum(r['ec_per_electron']))
    print('# twist   nseed   mean(Ec/N)        seed-SE')
    for t in sorted(bytw):
        x = bytw[t]
        print(f'{t:7d} {len(x):7d} {mean(x):+.10e} {se(x):.3e}')
    print('')
    seed_report('E_c/N at the input kappa_ph (fixed kappa)', rows, 'ec_per_electron', 'ec_se')
    print('')
    have_opt = any(not math.isnan(fnum(r.get('ec_opt'))) for r in rows)
    if have_opt:
        seed_report('E_c/N at kappa* (multi-kappa fit)  <-- production number', rows, 'ec_opt', 'ec_opt_se')
        print('')
        seed_report('kappa*', rows, 'kappa_opt', 'kappa_opt_se')
        print('')
        pt = [fnum(r.get('ec_pt')) for r in rows if not math.isnan(fnum(r.get('ec_pt')))]
        if pt:
            print(f'#   PT_wtilde E_c/N (mean over workers) = {mean(pt):+.6e}')
    else:
        print('# (no kappa grid in these runs: E_c is at the FIXED input kappa_ph and is not the')
        print('#  variational minimum -- rerun with nkappa>0 to obtain E_c(kappa*).)')


if __name__ == '__main__':
    main()
