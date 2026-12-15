#!/usr/bin/env python3
"""
compare_N32_N54.py
==================
Compare E_c/N ("ec") between two sweep_results.csv files (default: N=32 vs N=54)
at every grid point they share, and test agreement to within a percentage point.

Matching
--------
Grid points are matched on (rs, lambda_ref, om_index, ntwist).  N, lambda_N and the
raw omega_c are NOT keys: lambda_N differs between sizes by construction
(lambda_N = lambda_ref * sqrt(54/N)).  Rows with run_ok != 1 or a non-finite ec are
dropped.  Only the Python standard library is needed.

Quantity compared  (--quantity)
-------------------------------
  total        (default) N * ec  -- the total correlation energy.  At fixed N*lambda^2 and omega the
               perturbation-theory energy is N-independent, so ec itself scales ~1/N and N*ec is
               the quantity expected to agree between sizes.
  per_electron ec as stored in sweep_results.csv (expect ec_32/ec_54 ~ 54/32 = 1.69)
Errors are scaled by N for 'total'.

Percent difference
------------------
  --basis n54       (default)  100 * (ec_A - ec_B) / |ec_B|      B = the second file
  --basis n32                  100 * (ec_B - ec_A) / |ec_A|
  --basis symmetric            200 * (ec_A - ec_B) / (|ec_A| + |ec_B|)
The pass/fail test (--tol, default 1.0 %) uses the chosen basis.  All three are written.

Status column
-------------
  AGREE             |pct| <= tol
  AGREE_WITHIN_ERR  |pct| > tol, but |diff| <= tol% of |reference| + 2*sigma
                    (sigma = sqrt(se_A^2 + se_B^2): statistical noise could explain it)
  DISAGREE          larger than both

Usage
-----
  python3 compare_N32_N54.py
  python3 compare_N32_N54.py N32_sweep_results.csv N54_sweep_results.csv \\
          --out N32_vs_N54_comparison.csv --tol 1.0 --basis n54
"""
import argparse
import csv
import math
import sys
from collections import defaultdict


def load(path):
    rows, dups, dropped = {}, 0, 0
    with open(path, newline='') as fh:
        for r in csv.DictReader(fh):
            try:
                if r['run_ok'].strip() != '1':
                    dropped += 1
                    continue
                ec, se = float(r['ec']), float(r['ec_se'])
                if not (math.isfinite(ec) and math.isfinite(se)):
                    dropped += 1
                    continue
                key = (round(float(r['rs']), 6), round(float(r['lambda_ref']), 6),
                       int(r['om_index']), int(r['ntwist']))
            except (KeyError, ValueError):
                dropped += 1
                continue
            if key in rows:
                dups += 1
            rows[key] = r              # last one wins
    return rows, dups, dropped


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('file_a', nargs='?', default='N32_sweep_results.csv')
    ap.add_argument('file_b', nargs='?', default='N54_sweep_results.csv')
    ap.add_argument('--out', default='N32_vs_N54_comparison.csv')
    ap.add_argument('--tol', type=float, default=1.0, help='agreement tolerance in percent [1.0]')
    ap.add_argument('--basis', choices=['n54', 'n32', 'symmetric'], default='n54')
    ap.add_argument('--top', type=int, default=10, help='how many worst points to print [10]')
    ap.add_argument('--quantity', choices=['total', 'per_electron'], default='total',
                    help="compare N*ec ('total', default) or ec ('per_electron')")
    a = ap.parse_args()

    A, dupA, dropA = load(a.file_a)
    B, dupB, dropB = load(a.file_b)
    print(f'{a.file_a}: {len(A)} usable grid points ({dropA} dropped, {dupA} duplicate keys)')
    print(f'{a.file_b}: {len(B)} usable grid points ({dropB} dropped, {dupB} duplicate keys)')
    keys = sorted(set(A) & set(B))
    print(f'matched on (rs, lambda_ref, om_index, ntwist): {len(keys)}')
    print(f'only in A: {len(set(A) - set(B))}   only in B: {len(set(B) - set(A))}')
    if not keys:
        sys.exit('no common grid points; check the files and that both use the same grid')

    nA = next(iter(A.values()))['N']
    nB = next(iter(B.values()))['N']
    out_rows, mism = [], 0
    for k in keys:
        ra, rb = A[k], B[k]
        ea_raw, sa_raw = float(ra['ec']), float(ra['ec_se'])
        eb_raw, sb_raw = float(rb['ec']), float(rb['ec_se'])
        fa = int(ra['N']) if a.quantity == 'total' else 1
        fb = int(rb['N']) if a.quantity == 'total' else 1
        ea, sa, eb, sb = fa * ea_raw, fa * sa_raw, fb * eb_raw, fb * sb_raw
        diff = ea - eb
        sigma = math.hypot(sa, sb)
        pct_n54 = 100 * diff / abs(eb) if eb else math.nan
        pct_n32 = -100 * diff / abs(ea) if ea else math.nan   # (eb-ea)/|ea|
        den = abs(ea) + abs(eb)
        pct_sym = 200 * diff / den if den else math.nan
        pct = {'n54': pct_n54, 'n32': pct_n32, 'symmetric': pct_sym}[a.basis]
        ref = {'n54': abs(eb), 'n32': abs(ea), 'symmetric': den / 2}[a.basis]
        if not math.isfinite(pct):
            status = 'UNDEFINED'
        elif abs(pct) <= a.tol:
            status = 'AGREE'
        elif abs(diff) <= a.tol / 100 * ref + 2 * sigma:
            status = 'AGREE_WITHIN_ERR'
        else:
            status = 'DISAGREE'
        # shared parameters should be identical between the two sweeps
        same = all(abs(float(ra[c]) - float(rb[c])) <= 1e-6 * max(1.0, abs(float(ra[c])))
                   for c in ('omega_c', 'kappa_ph', 'vext_v', 'omega_pl', 'nseeds'))
        mism += (not same)
        pct_err = 100 * sigma / ref if ref else math.nan
        out_rows.append(dict(
            rs=ra['rs'], lambda_ref=ra['lambda_ref'], omega_c=ra['omega_c'], om_index=ra['om_index'],
            ntwist=ra['ntwist'], kappa_ph=ra['kappa_ph'], vext_v=ra['vext_v'], omega_pl=ra['omega_pl'],
            nseeds_A=ra['nseeds'], nseeds_B=rb['nseeds'],
            N_A=ra['N'], lambda_N_A=ra['lambda_N'], N_B=rb['N'], lambda_N_B=rb['lambda_N'],
            ec_A=f'{ea_raw:.8e}', ec_se_A=f'{sa_raw:.3e}', ec_B=f'{eb_raw:.8e}', ec_se_B=f'{sb_raw:.3e}',
            quantity=a.quantity, val_A=f'{ea:.8e}', val_se_A=f'{sa:.3e}', val_B=f'{eb:.8e}', val_se_B=f'{sb:.3e}',
            diff=f'{diff:.6e}', sigma_diff=f'{sigma:.3e}',
            z=f'{diff / sigma:.2f}' if sigma else 'nan',
            pct_diff=f'{pct:.4f}', pct_vs_B=f'{pct_n54:.4f}', pct_vs_A=f'{pct_n32:.4f}',
            pct_symmetric=f'{pct_sym:.4f}', pct_stat_error=f'{pct_err:.4f}',
            params_match=int(same), status=status))

    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), lineterminator='\n')
        w.writeheader()
        w.writerows(out_rows)

    # ---------------- summary ----------------
    def frac(rows, st):
        n = sum(r['status'] in st for r in rows)
        return f'{n}/{len(rows)} ({100 * n / len(rows):.1f}%)'

    print(f'\nA = N={nA} ({a.file_a})   B = N={nB} ({a.file_b})')
    print(f'quantity = {a.quantity}' + (' (N * ec)' if a.quantity == 'total' else ' (ec per electron)') +
          f'; basis = {a.basis}; tolerance = {a.tol}%')
    print(f'\nWithin {a.tol}%                       : {frac(out_rows, {"AGREE"})}')
    print(f'Within {a.tol}% or consistent w/ noise: {frac(out_rows, {"AGREE", "AGREE_WITHIN_ERR"})}')
    print(f'Disagree                          : {frac(out_rows, {"DISAGREE"})}')
    pc = sorted(abs(float(r['pct_diff'])) for r in out_rows if r['status'] != 'UNDEFINED')
    if pc:
        print(f'|pct diff|: median {pc[len(pc) // 2]:.3f}%   90th pct {pc[int(.9 * (len(pc) - 1))]:.3f}%   max {pc[-1]:.3f}%')
    sg = sorted(float(r['pct_diff']) for r in out_rows if r['status'] != 'UNDEFINED')
    if sg:
        print(f'signed pct diff: median {sg[len(sg) // 2]:+.3f}%   mean {sum(sg) / len(sg):+.3f}%   '
              f'(a median far from 0 = systematic offset, not noise)')
    if mism:
        print(f'WARNING: {mism} matched points differ in omega_c/kappa_ph/vext_v/omega_pl/nseeds '
              f'(see params_match=0)')

    for label, col in (('ntwist', 'ntwist'), ('lambda_ref', 'lambda_ref'), ('om_index', 'om_index')):
        g = defaultdict(list)
        for r in out_rows:
            g[float(r[col])].append(r)
        print(f'\nBy {label}:   within tol   |  median |pct|')
        for kv in sorted(g):
            rows = g[kv]
            vals = sorted(abs(float(r['pct_diff'])) for r in rows if r['status'] != 'UNDEFINED')
            med = vals[len(vals) // 2] if vals else math.nan
            print(f'  {kv:>8g}   {frac(rows, {"AGREE"}):>16}   {med:8.3f}%')

    worst = sorted((r for r in out_rows if r['status'] != 'UNDEFINED'),
                   key=lambda r: -abs(float(r['pct_diff'])))[:a.top]
    print(f'\nWorst {len(worst)} grid points:')
    print('   rs  lambda_ref  om_index  ntwist     val_A         val_B     pct_diff     z  status')
    for r in worst:
        print(f'  {float(r["rs"]):4g}  {float(r["lambda_ref"]):9g}  {r["om_index"]:>8}  {r["ntwist"]:>6}  '
              f'{float(r["val_A"]):12.4e}  {float(r["val_B"]):12.4e}  {float(r["pct_diff"]):9.3f}  '
              f'{r["z"]:>5}  {r["status"]}')
    print(f'\nFull table written to {a.out}')


if __name__ == '__main__':
    main()
