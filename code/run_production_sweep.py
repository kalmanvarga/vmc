#!/usr/bin/env python3
"""
run_production_sweep.py
=======================
Fully-parallel VMC production sweep over a (N, rs, lambda_ref, omega_c, ntwist) grid.

All workers across ALL grid points are submitted to a single process pool of
--jobs workers (default: all available CPUs).  The machine is fully utilised
from the first second to the last.  Per-grid-point analysis (analyze_parallel.py)
runs in a background thread as soon as the last worker for that grid point
finishes, so summary.txt files appear incrementally during the run.

λ(N) convention — FIXED DIMENSIONLESS COUPLING
    wtilde² = ω² + N λ²  defines the dimensionless coupling axis.
    λ(N) = λ_ref × sqrt(N_ref / N)     [N_ref = 54]

vext_v scaling — FIXED RATIO TO PLASMON ENERGY
    vext_v(rs) = vext_alpha × sqrt(3 / rs³)
    Default vext_alpha ≈ 1.3856 → vext_v = 0.30 Ha at rs = 4.0.
    Clamped at vext_max = 1.0 Ha with a warning.

kappa_ph
    Fixed at 1.0 for all grid points (kappa* observed in [0.7, 1.3]).
    Override with --kappa-ph.

Seeds
    --nseeds N  use the first N entries of [101, 202, 303, 404, 505, 606,
                707, 808, 909, 1010].  Default: 3 (preliminary quality).
                Use 6 for publication-quality error bars.

Grid defaults
    N      : 16, 54, 128
    rs     : 1.0 – 10.0  step 0.5
    λ_ref  : 0.10 – 1.50 step 0.10  (at N_ref = 54)
    ω_c    : 1/27.2 – 10/27.2  step 1/27.2  Ha
    ntwist : 1, 8, 27

Usage
-----
    # Preview without running
    python3 run_production_sweep.py --dry-run

    # Full sweep, 3 seeds, all CPUs
    nohup python3 run_production_sweep.py --outdir results/sweep > sweep.log 2>&1 &

    # Publication subset, 6 seeds
    python3 run_production_sweep.py --nseeds 6 --N 54 --rs-min 2 --rs-max 6 \\
        --outdir results/pub

    # Resume an interrupted run safely
    python3 run_production_sweep.py --outdir results/sweep

Key options
    --exe PATH           VMC executable          [./heg_pf_vmc_accuracy_v5]
    --outdir DIR         root output directory   [results/sweep]
    --nseeds N           seeds to use (1–10)     [3]
    --jobs N             parallel workers        [all available CPUs]
    --kappa-ph FLOAT     fixed kappa_ph          [1.0]
    --dry-run            print job table and exit
    --N / --rs-* / --lambda-* / --omega-* / --ntwist
    --vext-alpha FLOAT   vext_v = alpha×ω_pl     [1.3856]
    --vext-max FLOAT     hard cap on vext_v Ha   [1.0]

Output layout
    outdir/
      N{N}_rs{rs}_lref{lref}_om{om}_T{ntwist}/
        run.in              input template (shared by all workers for this point)
        twist_{i}/seed_{s}/
          input.in          per-worker namelist (twist vector + seed injected)
          run.out           raw Fortran output
        raw_results.csv     collated per-worker results
        kappa_scan.csv
        summary.txt         written as soon as this grid point completes
      sweep_results.csv     one row per grid point appended as they finish
"""

import argparse
import concurrent.futures
import math
import os
import re
import subprocess
import sys
import threading
from collections import defaultdict
from pathlib import Path

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

N_REF            = 54
HARTREE_EV       = 27.2
KAPPA_PH_DEFAULT = 1.0
VEXT_ALPHA_DEFAULT = 0.30 / math.sqrt(3.0 / 4.0**3)   # ≈ 1.3856
VEXT_MAX_DEFAULT   = 1.0   # Ha

SEED_POOL = [101, 202, 303, 404, 505, 606, 707, 808, 909, 1010]

N_SETTINGS = {
    16:  dict(ncell=2, ncut=6,  nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
    54:  dict(ncell=3, ncut=9,  nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
    128: dict(ncell=4, ncut=12, nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
}

# Keys injected per-worker; stripped from the shared template
WORKER_KEYS = ('ntwist', 'twist_mode', 'theta', 'seed')

FLOAT_RE = r'([+-]?[0-9.]+(?:[Ee][+-]?[0-9]+)?)'


# ---------------------------------------------------------------------------
# Physics helpers
# ---------------------------------------------------------------------------

def lambda_for_N(lambda_ref, N):
    return lambda_ref * math.sqrt(N_REF / N)


def plasmon_energy(rs):
    return math.sqrt(3.0 / rs**3)


def vext_for_rs(rs, alpha, vext_max):
    v = alpha * plasmon_energy(rs)
    if v > vext_max:
        return vext_max, True
    return v, False


def mp_twist(index, nside):
    i1 = index % nside
    i2 = (index // nside) % nside
    i3 = index // (nside * nside)
    return tuple((i + 0.5) / nside - 0.5 for i in (i1, i2, i3))


def worker_seed(base_seed, twist_index):
    """Unique seed per (base_seed, twist) — matches run_tabc_parallel.py."""
    return base_seed * 1000 + twist_index


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def fmt(x, decimals=4):
    return f"{x:.{decimals}f}".rstrip('0').rstrip('.')


def job_tag(N, rs, lref, om_index, ntwist):
    return f"N{N}_rs{fmt(rs)}_lref{fmt(lref)}__om{om_index:02d}_T{ntwist}"


def make_template(path, N, rs, lambda_c, omega_c, kappa_ph, vext_v):
    """Write the shared input template for one grid point.
    twist vector and seed are intentionally absent — injected per worker."""
    s = N_SETTINGS[N]
    lines = [
        "&vmcinput",
        f" nelec={N}, rs={rs:.6f}, photon='cavity',",
        f" omega_c={omega_c:.10f}, lambda_c={lambda_c:.10f}, npol=1,",
        f" vext_v={vext_v:.6f}, ncell={s['ncell']}, ncut={s['ncut']},",
        f" nblocks={s['nblocks']}, nsteps={s['nsteps']},",
        f" ndecorr={s['ndecorr']}, nequil={s['nequil']},",
        f" nopt=0, opt_jas=.false., use_bf=.false.,",
        f" kappa_ph={kappa_ph:.6f}, corr_ref=.true.,",
        f" tune_tau=.true., acc_target=0.57, verbose=.false.",
        "/",
    ]
    Path(path).write_text("\n".join(lines) + "\n")


def strip_keys(text, keys):
    """Remove worker-owned keys from a namelist string."""
    for key in keys:
        pat = re.compile(
            r'^\s*' + re.escape(key) + r'\s*=\s*[^\n/]*?,?\s*$\n?', re.I | re.M)
        text = pat.sub('', text)
        pat2 = re.compile(
            r'\b' + re.escape(key) +
            r'\s*=\s*(?:[-+0-9.eEdD]+\s*,\s*){0,2}[-+0-9.eEdD]+\s*,?', re.I)
        text = pat2.sub('', text)
    return text


def make_worker_input(template_text, out_path, theta, seed):
    """Inject twist vector and seed into a copy of the template."""
    text = template_text.rstrip()
    if text.endswith('/'):
        text = text[:-1].rstrip()
    text = strip_keys(text, WORKER_KEYS).rstrip()
    overrides = (
        "\n ntwist=1,\n"
        " twist_mode=1,\n"
        " theta=%.17g, %.17g, %.17g,\n" % theta +
        " seed=%d,\n" % seed
    )
    Path(out_path).write_text(text + overrides + "/\n")


# ---------------------------------------------------------------------------
# Per-worker execution and log parsing
# ---------------------------------------------------------------------------

def parse_log(path):
    text = Path(path).read_text(errors='replace')
    m_ec  = re.search(r'^#\s*E_c,el-ph /N\s*=\s*' + FLOAT_RE +
                      r'\s*\+/-\s*' + FLOAT_RE, text, re.M)
    if not m_ec:
        return {'ok': False, 'error': 'No E_c,el-ph /N line found'}
    m_acc  = re.search(r'^#\s*accept\s*=\s*' + FLOAT_RE, text, re.M)
    m_tau  = re.search(r'\(tau\s*=\s*' + FLOAT_RE, text)
    m_ess  = re.search(r'ESS / N\s*=\s*' + FLOAT_RE, text)
    m_pt   = re.search(r'E_c,el-ph /N \(PT\)\s*=\s*' + FLOAT_RE, text)
    m_kopt = re.search(r'^#KOPT\s+' + r'\s+'.join([FLOAT_RE] * 5), text, re.M)
    out = {
        'ok':        True,
        'ec':        float(m_ec.group(1)),
        'ec_se':     float(m_ec.group(2)),
        'accept':    float(m_acc.group(1)) if m_acc else math.nan,
        'tau':       float(m_tau.group(1)) if m_tau else math.nan,
        'ess_ratio': float(m_ess.group(1)) if m_ess else math.nan,
        'ec_pt':     float(m_pt.group(1))  if m_pt  else math.nan,
        'kappa_opt':    math.nan, 'kappa_opt_se': math.nan,
        'ec_opt':       math.nan, 'ec_opt_se':    math.nan,
    }
    if m_kopt:
        out.update(
            kappa_opt=float(m_kopt.group(1)),
            kappa_opt_se=float(m_kopt.group(2)),
            ec_opt=float(m_kopt.group(3)),
            ec_opt_se=float(m_kopt.group(4)),
        )
    out['kscan'] = [
        tuple(float(x) for x in m.groups())
        for m in re.finditer(
            r'^#KSCAN\s+' + r'\s+'.join([FLOAT_RE] * 4), text, re.M)
    ]
    return out


def run_one(job):
    """Execute one VMC worker.  Returns everything needed to collate results."""
    twist_idx, theta, base_seed, seed, template_text, exe, job_dir, resume = job

    wdir = Path(job_dir) / f'twist_{twist_idx:04d}' / f'seed_{base_seed}'
    wdir.mkdir(parents=True, exist_ok=True)
    infile  = wdir / 'input.in'
    outfile = wdir / 'run.out'

    # Resume: skip if already completed successfully
    if resume and outfile.exists():
        parsed = parse_log(outfile)
        if parsed['ok']:
            return twist_idx, theta, base_seed, seed, 'SKIP', parsed

    make_worker_input(template_text, infile, theta, seed)
    try:
        with outfile.open('w') as fh, infile.open('r') as fin:
            p = subprocess.run([str(exe)], stdin=fin,
                               stdout=fh, stderr=subprocess.STDOUT)
        parsed = parse_log(outfile)
        if p.returncode != 0:
            return twist_idx, theta, base_seed, seed, 'FAIL', \
                   {'ok': False, 'error': f'exit {p.returncode}'}
        return twist_idx, theta, base_seed, seed, 'DONE', parsed
    except Exception as exc:
        return twist_idx, theta, base_seed, seed, 'FAIL', \
               {'ok': False, 'error': str(exc)}


# ---------------------------------------------------------------------------
# Per-grid-point collation and analysis
# ---------------------------------------------------------------------------

def write_csvs(job_dir, rows):
    """Write raw_results.csv and kappa_scan.csv for one grid point."""
    csv_path = Path(job_dir) / 'raw_results.csv'
    with csv_path.open('w') as f:
        f.write('twist,theta_x,theta_y,theta_z,seed,worker_seed,status,'
                'ec_per_electron,ec_se,acceptance,tau,ess_ratio,ec_pt,'
                'kappa_opt,kappa_opt_se,ec_opt,ec_opt_se\n')
        for twist_idx, th, base, seed, status, p in \
                sorted(rows, key=lambda r: (r[0], r[2])):
            if p.get('ok'):
                f.write(
                    f'{twist_idx},{th[0]:.17g},{th[1]:.17g},{th[2]:.17g},'
                    f'{base},{seed},{status},'
                    f'{p["ec"]:.12e},{p["ec_se"]:.12e},'
                    f'{p["accept"]:.8f},{p["tau"]:.8f},{p["ess_ratio"]:.8f},'
                    f'{p["ec_pt"]:.12e},'
                    f'{p["kappa_opt"]:.8f},{p["kappa_opt_se"]:.8f},'
                    f'{p["ec_opt"]:.12e},{p["ec_opt_se"]:.12e}\n'
                )
            else:
                f.write(
                    f'{twist_idx},{th[0]:.17g},{th[1]:.17g},{th[2]:.17g},'
                    f'{base},{seed},{status},,,,,,,,,,\n'
                )

    ks_path = Path(job_dir) / 'kappa_scan.csv'
    with ks_path.open('w') as f:
        f.write('twist,seed,kappa,ec_per_electron,ec_se,ess_ratio\n')
        for twist_idx, th, base, seed, status, p in \
                sorted(rows, key=lambda r: (r[0], r[2])):
            for k, ec, se, ess in p.get('kscan', []):
                f.write(f'{twist_idx},{base},{k:.6f},'
                        f'{ec:.12e},{se:.12e},{ess:.8f}\n')


def run_analyze(job_dir, summary_path):
    """Run analyze_parallel.py on job_dir/raw_results.csv."""
    analyzer = Path(__file__).parent / 'analyze_parallel.py'
    if not analyzer.exists():
        analyzer = 'analyze_parallel.py'
    csv_path = Path(job_dir) / 'raw_results.csv'
    if not csv_path.exists():
        return False
    with open(summary_path, 'w') as fout:
        return subprocess.run(
            [sys.executable, str(analyzer), str(csv_path)],
            stdout=fout, stderr=subprocess.STDOUT,
        ).returncode == 0


def extract_ec(summary_path):
    """Extract (E_c/N, SE) from summary.txt — tries kappa* block then fixed-kappa."""
    text = Path(summary_path).read_text(errors='replace')
    for pattern in [
        r'#\s*-+\s*E_c/N at kappa\*.*?-+\s*\n',
        r'#\s*-+\s*E_c/N at the input kappa_ph.*?-+\s*\n',
    ]:
        mean_m = re.search(
            pattern + r'(?:.*\n)*?#\s*MEAN\s*=\s*([+-]?\S+)', text, re.I)
        se_m = re.search(
            pattern + r'(?:.*\n)*?#\s*SE \(across seeds\)\s*=\s*(\S+)',
            text, re.I)
        if mean_m:
            try:
                return (float(mean_m.group(1)),
                        float(se_m.group(1)) if se_m else math.nan)
            except ValueError:
                pass
    return math.nan, math.nan


# ---------------------------------------------------------------------------
# Grid builder
# ---------------------------------------------------------------------------

def build_grid(args):
    ns = [int(x) for x in args.N.split(',')]

    def frange(lo, hi, step):
        n = round((hi - lo) / step)
        return [round(lo + i * step, 8) for i in range(n + 1)]

    rs_vals   = frange(args.rs_min,     args.rs_max,     args.rs_step)
    lref_vals = frange(args.lambda_min, args.lambda_max, args.lambda_step)
    om_min    = round(args.omega_min  * HARTREE_EV)
    om_max    = round(args.omega_max  * HARTREE_EV)
    om_step   = max(1, round(args.omega_step * HARTREE_EV))
    om_idxs   = list(range(om_min, om_max + 1, om_step))
    ntwists   = [int(x) for x in args.ntwist.split(',')]

    return [
        (N, rs, lref, om_idx, nt)
        for N      in ns
        for rs     in rs_vals
        for lref   in lref_vals
        for om_idx in om_idxs
        for nt     in ntwists
    ]


def available_cpus():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description='Fully-parallel VMC sweep — one process pool across all grid points.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('--exe',    default='./heg_pf_vmc_accuracy_v5')
    ap.add_argument('--outdir', default='results/sweep')
    ap.add_argument('--nseeds', type=int, default=3,
                    help=f'Seeds to use (1–{len(SEED_POOL)}); '
                         f'pool={SEED_POOL}  [default: 3]')
    ap.add_argument('--jobs',   type=int, default=0,
                    help='Parallel workers (0 = all available CPUs)')
    ap.add_argument('--kappa-ph', type=float, default=KAPPA_PH_DEFAULT)
    ap.add_argument('--dry-run',  action='store_true')
    ap.add_argument('--no-resume', action='store_true',
                    help='Re-run all workers even if output already exists')

    ap.add_argument('--N',           default='16,54,128')
    ap.add_argument('--rs-min',      type=float, default=1.0)
    ap.add_argument('--rs-max',      type=float, default=10.0)
    ap.add_argument('--rs-step',     type=float, default=0.5)
    ap.add_argument('--lambda-min',  type=float, default=0.10)
    ap.add_argument('--lambda-max',  type=float, default=1.50)
    ap.add_argument('--lambda-step', type=float, default=0.10)
    ap.add_argument('--omega-min',   type=float, default=1.0 / HARTREE_EV)
    ap.add_argument('--omega-max',   type=float, default=10.0 / HARTREE_EV)
    ap.add_argument('--omega-step',  type=float, default=1.0 / HARTREE_EV)
    ap.add_argument('--ntwist',      default='1,8,27')
    ap.add_argument('--vext-alpha',  type=float, default=VEXT_ALPHA_DEFAULT)
    ap.add_argument('--vext-max',    type=float, default=VEXT_MAX_DEFAULT)

    args = ap.parse_args()

    if not 1 <= args.nseeds <= len(SEED_POOL):
        ap.error(f'--nseeds must be 1–{len(SEED_POOL)}')

    seeds  = SEED_POOL[:args.nseeds]
    exe    = Path(args.exe).resolve()
    root   = Path(args.outdir).resolve()
    resume = not args.no_resume
    grid   = build_grid(args)

    # Load completed set early so dry-run can show accurate counts
    sweep_csv_preview = root / 'sweep_results.csv'
    completed_preview = set()
    if sweep_csv_preview.exists():
        with sweep_csv_preview.open() as fh:
            for line in fh:
                parts = line.strip().split(',')
                if len(parts) >= 14:
                    try:
                        if parts[13] == '1':
                            completed_preview.add((
                                int(parts[0]), float(parts[1]),
                                float(parts[2]), int(parts[5]), int(parts[6])))
                    except (ValueError, IndexError):
                        pass

    # ------------------------------------------------------------------ #
    # Dry run                                                             #
    # ------------------------------------------------------------------ #
    if args.dry_run:
        ncpu = available_cpus()
        pending = [(N,rs,lref,om_idx,nt) for N,rs,lref,om_idx,nt in grid
                   if (N,rs,lref,om_idx,nt) not in completed_preview]
        total_workers = sum(nt * args.nseeds for (_,_,_,_,nt) in pending)
        print(f'# Grid points       : {len(grid)} total, '
              f'{len(completed_preview)} already done, '
              f'{len(pending)} to run')
        print(f'# Workers (to run)  : {total_workers}')
        print(f'# CPUs available    : {ncpu}')
        print(f'# Seeds ({args.nseeds})         : {seeds}')
        print(f'# kappa_ph          : {args.kappa_ph}')
        print(f'# vext_alpha        : {args.vext_alpha:.4f}  '
              f'vext_max : {args.vext_max:.2f} Ha')
        print(f'#')
        print(f"# {'N':>4}  {'rs':>6}  {'λ_ref':>7}  {'ω_c (Ha)':>12}  "
              f"{'λ(N)':>9}  {'vext_v':>8}  {'ntwist':>6}  {'workers':>7}  status")
        for N, rs, lref, om_idx, nt in grid:
            lN = lambda_for_N(lref, N)
            om = om_idx / HARTREE_EV
            vv, clamped = vext_for_rs(rs, args.vext_alpha, args.vext_max)
            flag = ' [CAP]' if clamped else ''
            nw = nt * args.nseeds
            done = 'DONE' if (N,rs,lref,om_idx,nt) in completed_preview else 'pending'
            print(f"  {N:>4}  {rs:>6.2f}  {lref:>7.3f}  {om:>12.6f}  "
                  f"{lN:>9.5f}  {vv:>8.5f}{flag}  {nt:>6}  {nw:>7}  {done}")
        return

    if not exe.exists():
        sys.exit(f'Executable not found: {exe}')

    root.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ #
    # Load already-completed grid points from sweep_results.csv.         #
    # A grid point is complete if it has a row with run_ok=1.            #
    # These are skipped entirely: no workers submitted, no CSV append.   #
    # ------------------------------------------------------------------ #
    sweep_csv = root / 'sweep_results.csv'
    csv_lock  = threading.Lock()

    completed_gp = set()   # (N, rs, lref, om_idx, ntwist)
    if sweep_csv.exists():
        with sweep_csv.open() as fh:
            for line in fh:
                parts = line.strip().split(',')
                if len(parts) < 14:
                    continue
                try:
                    if parts[13] == '1':   # run_ok column
                        completed_gp.add((
                            int(parts[0]),    # N
                            float(parts[1]),  # rs
                            float(parts[2]),  # lambda_ref
                            int(parts[5]),    # om_index
                            int(parts[6]),    # ntwist
                        ))
                except (ValueError, IndexError):
                    pass
        if completed_gp:
            print(f'# Resuming: {len(completed_gp)} grid points already '
                  f'complete in sweep_results.csv — skipping.', flush=True)

    # ------------------------------------------------------------------ #
    # Build the flat worker list and the per-grid-point bookkeeping       #
    # ------------------------------------------------------------------ #

    # gp_meta[tag] = dict with grid-point parameters
    # gp_pending[tag] = number of workers not yet finished
    # gp_rows[tag] = list of completed worker result tuples
    gp_meta    = {}
    gp_pending = {}
    gp_rows    = defaultdict(list)
    gp_lock    = threading.Lock()   # protects gp_pending and gp_rows

    all_workers = []   # list of job tuples for run_one

    for N, rs, lref, om_idx, ntwist in grid:
        # Skip grid points already recorded as successful in the CSV
        if (N, rs, lref, om_idx, ntwist) in completed_gp:
            continue

        lambda_c        = lambda_for_N(lref, N)
        omega_c         = om_idx / HARTREE_EV
        omega_pl        = plasmon_energy(rs)
        vext_v, clamped = vext_for_rs(rs, args.vext_alpha, args.vext_max)
        tag             = job_tag(N, rs, lref, om_idx, ntwist)
        job_dir         = root / tag

        if clamped:
            print(f'WARNING: {tag}  rs={rs} → vext_v capped at '
                  f'{args.vext_max:.2f} Ha (ω_pl={omega_pl:.4f})', flush=True)

        job_dir.mkdir(parents=True, exist_ok=True)

        # Write the shared template once
        template_path = job_dir / 'run.in'
        make_template(template_path, N, rs, lambda_c, omega_c,
                      args.kappa_ph, vext_v)
        template_text = template_path.read_text()

        nside = round(ntwist ** (1 / 3))
        if nside ** 3 != ntwist:
            sys.exit(f'ntwist={ntwist} is not a perfect cube')

        n_workers = ntwist * len(seeds)
        gp_meta[tag] = dict(
            N=N, rs=rs, lref=lref, lambda_c=lambda_c,
            omega_c=omega_c, om_idx=om_idx, ntwist=ntwist,
            omega_pl=omega_pl, vext_v=vext_v,
            kappa_ph=args.kappa_ph, nseeds=args.nseeds,
            job_dir=job_dir,
        )
        gp_pending[tag] = n_workers

        for twist_idx in range(1, ntwist + 1):
            theta = mp_twist(twist_idx - 1, nside)
            for base_seed in seeds:
                seed = worker_seed(base_seed, twist_idx)
                all_workers.append((
                    twist_idx, theta, base_seed, seed,
                    template_text, exe, job_dir, resume,
                ))

    total_workers = len(all_workers)
    ncpu = available_cpus()
    n_jobs = args.jobs if args.jobs > 0 else ncpu

    # ------------------------------------------------------------------ #
    # CSV header (written once; sweep_csv already set above)             #
    # ------------------------------------------------------------------ #
    if not sweep_csv.exists():
        sweep_csv.write_text(
            'N,rs,lambda_ref,lambda_N,omega_c,om_index,ntwist,'
            'kappa_ph,vext_v,omega_pl,nseeds,'
            'ec,ec_se,run_ok\n'
        )

    # ------------------------------------------------------------------ #
    # Banner                                                              #
    # ------------------------------------------------------------------ #
    print(f'# Grid points    : {len(grid)}', flush=True)
    print(f'# Total workers  : {total_workers}', flush=True)
    print(f'# CPUs available : {ncpu}  →  pool size: {n_jobs}', flush=True)
    print(f'# Seeds ({args.nseeds})      : {seeds}', flush=True)
    print(f'# kappa_ph       : {args.kappa_ph}  (fixed)', flush=True)
    print(f'# vext scaling   : {args.vext_alpha:.4f} × ω_pl  '
          f'[cap {args.vext_max:.2f} Ha]', flush=True)
    print(f'# λ(N) conv      : fixed N λ²  (N_ref={N_REF})', flush=True)
    print(f'# Resume         : {resume}', flush=True)

    # ------------------------------------------------------------------ #
    # Callback: runs in the main thread via a future's add_done_callback  #
    # Triggered after every completed worker future.                       #
    # When a grid point's pending count hits zero, writes CSVs and        #
    # launches analyze_parallel.py in a background thread.               #
    # ------------------------------------------------------------------ #

    completed_count = [0]   # mutable counter, accessed under gp_lock

    def on_worker_done(fut, tag):
        twist_idx, theta, base_seed, seed, status, parsed = fut.result()

        # Progress line
        ok_str = (f'Ec/N={parsed["ec"]:+.8e} SE={parsed["ec_se"]:.3e} '
                  f'acc={parsed["accept"]:.3f}') if parsed.get('ok') else \
                 f'ERROR={parsed.get("error")}'
        print(f'  [{tag}] twist={twist_idx:3d} seed={base_seed} '
              f'{status}  {ok_str}', flush=True)

        with gp_lock:
            gp_rows[tag].append(
                (twist_idx, theta, base_seed, seed, status, parsed))
            gp_pending[tag] -= 1
            completed_count[0] += 1
            done = completed_count[0]
            all_done_for_point = (gp_pending[tag] == 0)

        print(f'  [progress] {done}/{total_workers} workers done', flush=True)

        if all_done_for_point:
            # Fire analysis in a background thread so the pool keeps running
            def analyse():
                meta = gp_meta[tag]
                jd   = meta['job_dir']
                rows = list(gp_rows[tag])

                print(f'\n>>> Analysing {tag} ({len(rows)} workers) …',
                      flush=True)
                write_csvs(jd, rows)
                summary_path = jd / 'summary.txt'
                run_ok = run_analyze(jd, summary_path)

                ec, ec_se = math.nan, math.nan
                if run_ok and summary_path.exists():
                    ec, ec_se = extract_ec(summary_path)

                print(f'>>> {tag}  E_c/N = {ec:.6e} ± {ec_se:.2e}',
                      flush=True)

                with csv_lock:
                    with sweep_csv.open('a') as f:
                        f.write(
                            f'{meta["N"]},{meta["rs"]:.4f},'
                            f'{meta["lref"]:.4f},{meta["lambda_c"]:.6f},'
                            f'{meta["omega_c"]:.8f},{meta["om_idx"]},'
                            f'{meta["ntwist"]},'
                            f'{meta["kappa_ph"]:.4f},{meta["vext_v"]:.6f},'
                            f'{meta["omega_pl"]:.6f},{meta["nseeds"]},'
                            f'{ec:.8e},{ec_se:.8e},{int(run_ok)}\n'
                        )

            threading.Thread(target=analyse, daemon=True).start()

    # ------------------------------------------------------------------ #
    # Submit all workers to the pool                                      #
    # ------------------------------------------------------------------ #
    print(f'\n# Submitting {total_workers} workers to pool …', flush=True)

    with concurrent.futures.ProcessPoolExecutor(max_workers=n_jobs) as pool:
        for job in all_workers:
            # Extract tag from job_dir (5th-to-last element)
            job_dir_path = job[6]   # position in the tuple
            tag = Path(job_dir_path).name
            fut = pool.submit(run_one, job)
            fut.add_done_callback(lambda f, t=tag: on_worker_done(f, t))

        # Block until all futures are done (the pool context manager does this)

    # Wait for any still-running analysis threads
    for t in threading.enumerate():
        if t.daemon and t.name != 'MainThread':
            t.join(timeout=60)

    print(f'\n# Sweep complete.  Results: {sweep_csv}', flush=True)


if __name__ == '__main__':
    main()
