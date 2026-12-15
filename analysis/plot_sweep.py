#!/usr/bin/env python3
"""
plot_sweep.py
=============
Plot E_c/N from sweep_results.csv in two ways:

  Panel A — E_c vs cavity frequency ω_c, one curve per λ_ref
  Panel B — E_c vs λ_ref,             one curve per ω_c

Both panels are produced for a user-chosen (N, ntwist, rs) combination.
Each plot is one figure saved as a PDF and PNG.

Usage
-----
    # Interactive: choose N, ntwist, rs from the data
    python3 plot_sweep.py sweep_results.csv

    # Non-interactive
    python3 plot_sweep.py sweep_results.csv --N 54 --ntwist 27 --rs 4.0

    # Save to a specific directory
    python3 plot_sweep.py sweep_results.csv --N 54 --ntwist 27 --rs 4.0 \\
        --outdir figures/

    # Show an interactive window instead of (or as well as) saving
    python3 plot_sweep.py sweep_results.csv --N 54 --ntwist 27 --rs 4.0 --show

    # Override axis limits
    python3 plot_sweep.py sweep_results.csv --N 54 --ntwist 27 --rs 4.0 \\
        --ec-min -0.01 --ec-max 0

Options
-------
    --N        INT     system size to plot              [prompted if omitted]
    --ntwist   INT     twist count to plot              [prompted if omitted]
    --rs       FLOAT   Wigner-Seitz radius to plot      [prompted if omitted]
    --outdir   DIR     directory for saved figures      [same dir as CSV]
    --show             open an interactive matplotlib window
    --no-save          do not save PDF/PNG files
    --ec-min   FLOAT   y-axis lower bound (both panels)
    --ec-max   FLOAT   y-axis upper bound (both panels)
    --hartree          plot E_c in Ha (default: mHa)
    --skip-failed      silently drop rows where run_ok=0 [default: warn]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.cm as cm

HARTREE_EV = 27.2   # for axis label only


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_csv(path):
    df = pd.read_csv(path)
    required = {'N', 'rs', 'lambda_ref', 'omega_c', 'ntwist',
                'ec', 'ec_se', 'run_ok'}
    missing = required - set(df.columns)
    if missing:
        sys.exit(f'CSV is missing columns: {missing}\n'
                 f'Available: {list(df.columns)}')
    return df


def pick(label, values, fmt=str):
    """Interactive prompt to choose one value from a list."""
    vals = sorted(values)
    print(f'\nAvailable {label}: {[fmt(v) for v in vals]}')
    while True:
        raw = input(f'Choose {label}: ').strip()
        try:
            chosen = type(vals[0])(raw)   # cast to same type as the data
            if chosen in vals:
                return chosen
        except (ValueError, TypeError):
            pass
        print(f'  Please enter one of: {[fmt(v) for v in vals]}')


def choose_params(df, args):
    """Return (N, ntwist, rs) either from args or interactively."""
    N = args.N
    if N is None:
        N = pick('N', df['N'].unique(), fmt=int)
    else:
        N = int(N)

    ntwist = args.ntwist
    if ntwist is None:
        sub = df[df['N'] == N]
        ntwist = pick('ntwist', sub['ntwist'].unique(), fmt=int)
    else:
        ntwist = int(ntwist)

    rs = args.rs
    if rs is None:
        sub = df[(df['N'] == N) & (df['ntwist'] == ntwist)]
        rs = pick('rs', sub['rs'].unique(), fmt=lambda x: f'{x:.2f}')
    else:
        rs = float(rs)

    return N, ntwist, rs


def subset(df, N, ntwist, rs, skip_failed, tol=1e-6):
    """Filter to the chosen (N, ntwist, rs) slice."""
    mask = (
        (df['N'] == N) &
        (df['ntwist'] == ntwist) &
        (np.abs(df['rs'] - rs) < tol)
    )
    d = df[mask].copy()
    if d.empty:
        sys.exit(f'No data found for N={N}, ntwist={ntwist}, rs={rs}.\n'
                 f'Check available values with --dry-run or omit --N/--ntwist/--rs.')
    failed = (d['run_ok'] == 0).sum()
    if failed:
        msg = f'WARNING: {failed} rows have run_ok=0 and will be excluded.'
        if skip_failed:
            print(msg)
        else:
            print(msg)
    d = d[d['run_ok'] == 1]
    if d.empty:
        sys.exit('No successful runs remain after filtering run_ok=0.')
    return d


def make_colormap(n, cmap_name="viridis"):
    try:
        cmap = matplotlib.colormaps[cmap_name].resampled(max(n, 2))
    except AttributeError:
        cmap = cm.get_cmap(cmap_name, max(n, 2))
    return [cmap(i / max(n - 1, 1)) for i in range(n)]


def ec_label(hartree):
    return r'$E_c/N$  (Ha)' if hartree else r'$E_c/N$  (mHa)'


def scale(ec, ec_se, hartree):
    factor = 1.0 if hartree else 1e3
    return ec * factor, ec_se * factor


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_vs_omega(ax, d, hartree, ec_lim):
    """Panel A: E_c vs ω_c, one curve per λ_ref."""
    lambdas = sorted(d['lambda_ref'].unique())
    colors  = make_colormap(len(lambdas))

    for lref, color in zip(lambdas, colors):
        sub = d[d['lambda_ref'] == lref].sort_values('omega_c')
        omega_c = sub['omega_c'].values
        ec, ec_se = scale(sub['ec'].values, sub['ec_se'].values, hartree)

        ax.errorbar(
            omega_c * HARTREE_EV,   # convert to eV for readability (ω in units of 1/27.2)
            ec, yerr=ec_se,
            fmt='o-', color=color, markersize=4, linewidth=1.2,
            capsize=3, label=fr'$\lambda_{{ref}}={lref:.2f}$',
        )

    ax.set_xlabel(r'$\omega_c$  (eV)', fontsize=12)
    ax.set_ylabel(ec_label(hartree), fontsize=12)
    ax.set_title(r'$E_c/N$ vs cavity frequency', fontsize=13)
    if ec_lim:
        ax.set_ylim(ec_lim)
    ax.axhline(0, color='k', linewidth=0.5, linestyle='--')
    ax.legend(fontsize=7, ncol=max(1, len(lambdas) // 8),
              loc='best', framealpha=0.7)
    ax.grid(True, alpha=0.3)


def plot_vs_lambda(ax, d, hartree, ec_lim):
    """Panel B: E_c vs λ_ref, one curve per ω_c."""
    omegas = sorted(d['omega_c'].unique())
    colors = make_colormap(len(omegas), cmap_name='plasma')

    for omega_c, color in zip(omegas, colors):
        sub = d[d['omega_c'] == omega_c].sort_values('lambda_ref')
        lref  = sub['lambda_ref'].values
        ec, ec_se = scale(sub['ec'].values, sub['ec_se'].values, hartree)
        om_label = f'{omega_c * HARTREE_EV:.2f} eV'

        ax.errorbar(
            lref, ec, yerr=ec_se,
            fmt='s-', color=color, markersize=4, linewidth=1.2,
            capsize=3, label=fr'$\omega_c={om_label}$',
        )

    ax.set_xlabel(r'$\lambda_{ref}$  (at $N_{ref}=54$)', fontsize=12)
    ax.set_ylabel(ec_label(hartree), fontsize=12)
    ax.set_title(r'$E_c/N$ vs coupling strength', fontsize=13)
    if ec_lim:
        ax.set_ylim(ec_lim)
    ax.axhline(0, color='k', linewidth=0.5, linestyle='--')
    ax.legend(fontsize=7, ncol=max(1, len(omegas) // 6),
              loc='best', framealpha=0.7)
    ax.grid(True, alpha=0.3)


def make_figure(d, N, ntwist, rs, hartree, ec_lim):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle(
        fr'$N={N}$,  $n_{{twist}}={ntwist}$,  $r_s={rs:.2f}$',
        fontsize=14, y=1.02,
    )
    plot_vs_omega(axes[0], d, hartree, ec_lim)
    plot_vs_lambda(axes[1], d, hartree, ec_lim)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description='Plot E_c from sweep_results.csv.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('csv', help='Path to sweep_results.csv')
    ap.add_argument('--N',       type=int,   default=None)
    ap.add_argument('--ntwist',  type=int,   default=None)
    ap.add_argument('--rs',      type=float, default=None)
    ap.add_argument('--outdir',  default=None,
                    help='Directory for saved figures [same dir as CSV]')
    ap.add_argument('--show',    action='store_true',
                    help='Open interactive matplotlib window')
    ap.add_argument('--no-save', action='store_true',
                    help='Do not save PDF/PNG files')
    ap.add_argument('--ec-min',  type=float, default=None)
    ap.add_argument('--ec-max',  type=float, default=None)
    ap.add_argument('--hartree', action='store_true',
                    help='Plot in Ha instead of mHa')
    ap.add_argument('--skip-failed', action='store_true',
                    help='Silently drop rows where run_ok=0')

    args = ap.parse_args()

    if not args.show:
        matplotlib.use('Agg')   # non-interactive backend when not showing

    csv_path = Path(args.csv)
    if not csv_path.exists():
        sys.exit(f'File not found: {csv_path}')

    df = load_csv(csv_path)
    N, ntwist, rs = choose_params(df, args)
    d  = subset(df, N, ntwist, rs, args.skip_failed)

    n_lambda = d['lambda_ref'].nunique()
    n_omega  = d['omega_c'].nunique()
    print(f'\nPlotting: N={N}, ntwist={ntwist}, rs={rs:.2f}  '
          f'({n_lambda} λ values × {n_omega} ω values = {len(d)} points)')

    ec_lim = None
    if args.ec_min is not None or args.ec_max is not None:
        factor = 1.0 if args.hartree else 1e3
        lo = args.ec_min * factor if args.ec_min is not None else None
        hi = args.ec_max * factor if args.ec_max is not None else None
        ec_lim = (lo, hi)

    fig = make_figure(d, N, ntwist, rs, args.hartree, ec_lim)

    if not args.no_save:
        outdir = Path(args.outdir) if args.outdir else csv_path.parent
        outdir.mkdir(parents=True, exist_ok=True)
        stem = f'sweep_N{N}_T{ntwist}_rs{rs:.2f}'
        for ext in ('pdf', 'png'):
            fpath = outdir / f'{stem}.{ext}'
            fig.savefig(fpath, dpi=150, bbox_inches='tight')
            print(f'Saved: {fpath}')

    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
