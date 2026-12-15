#!/usr/bin/env python3
"""
submit_sweep.py
===============
TORQUE submission system for the VMC production sweep.
Python 3.4 compatible — no f-strings, no pandas, no numpy.

What this does
--------------
1. Builds the full (N, rs, lambda_ref, omega_c, ntwist) grid.
2. Writes one PBS job script per grid point into  <outdir>/jobs/.
3. Submits all job scripts with qsub (or just prints them with --dry-run).

Each PBS job
------------
- Runs on one node, using all available cores on that node.
- Compiles heg_pf_vmc_accuracy_v5.f90 with gfortran on the node
  (the shared filesystem means the source is always visible).
- Runs all (twist x seed) workers for that grid point in parallel
  using Python's multiprocessing, writing results to the shared filesystem.
- On completion, runs analyze_parallel.py and appends one row to
  sweep_results.csv (with a file lock so concurrent jobs don't collide).

Queue strategy
--------------
  normal / fast / slow / debug : no walltime limit  -> use these by default
  snail                        : 100 h limit        -> safest for long jobs
  backup                       : 48 h limit
  blitz                        : 6 h limit, max 2 procs -> skip

Recommended queue: 'normal'  (no limit, fastnode machines have 6 cores each)

Usage
-----
  # Preview the grid and job scripts without submitting
  python3 submit_sweep.py --dry-run

  # Submit everything
  python3 submit_sweep.py --outdir /path/to/shared/sweep

  # Submit a subset
  python3 submit_sweep.py --N 54 --rs-min 2 --rs-max 6 --ntwist 27 \\
      --outdir /path/to/shared/sweep

  # Resume: already-completed grid points are skipped automatically
  python3 submit_sweep.py --outdir /path/to/shared/sweep

Key options
  --outdir DIR         root output directory  [./results/sweep]
  --src    PATH        Fortran source file    [./heg_pf_vmc_accuracy_v5.f90]
  --queue  NAME        PBS queue to use       [normal]
  --ppn    N           cores per node         [6]
  --walltime HH:MM:SS  override walltime      [none]
  --nseeds N           seeds to use (1-10)    [3]
  --kappa-ph FLOAT     fixed kappa_ph         [1.0]
  --dry-run            write job scripts but do not qsub
  --N / --rs-* / --lambda-* / --omega-* / --ntwist

Filesystem layout
  <outdir>/
    src/
      heg_pf_vmc_accuracy_v5.f90    copy of source (shared across nodes)
    jobs/
      <tag>.pbs                     one PBS script per grid point
    N{N}_rs{rs}_lref{lref}_om{om}_T{nt}/
      run.in                        input template
      twist_{i}/seed_{s}/
        input.in
        run.out
      raw_results.csv
      kappa_scan.csv
      summary.txt
    sweep_results.csv               one row per completed grid point
    sweep_results.lock              file lock (deleted after each write)
"""

from __future__ import print_function
import argparse
import math
import os
import shutil
import subprocess
import sys
import time

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

N_REF            = 54
HARTREE_EV       = 27.2
KAPPA_PH_DEFAULT = 1.0
VEXT_ALPHA_DEFAULT = 0.30 / math.sqrt(3.0 / 4.0**3)   # 1.3856
VEXT_MAX_DEFAULT   = 1.0

SEED_POOL = [101, 202, 303, 404, 505, 606, 707, 808, 909, 1010]

N_SETTINGS = {
    16:  dict(ncell=2, ncut=6,  nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
    54:  dict(ncell=3, ncut=9,  nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
    128: dict(ncell=4, ncut=12, nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
}

# Worker keys that the launcher injects per-worker (stripped from template)
WORKER_KEYS = ('ntwist', 'twist_mode', 'theta', 'seed')

# ---------------------------------------------------------------------------
# Physics helpers
# ---------------------------------------------------------------------------

def lambda_for_N(lambda_ref, N):
    return lambda_ref * math.sqrt(float(N_REF) / N)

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
    return base_seed * 1000 + twist_index

# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------

def fmt(x, decimals=4):
    s = '{0:.{1}f}'.format(x, decimals)
    return s.rstrip('0').rstrip('.')

def job_tag(N, rs, lref, om_index, ntwist):
    return 'N{0}_rs{1}_lref{2}__om{3:02d}_T{4}'.format(
        N, fmt(rs), fmt(lref), om_index, ntwist)

# ---------------------------------------------------------------------------
# Grid builder
# ---------------------------------------------------------------------------

def frange(lo, hi, step):
    n = int(round((hi - lo) / step))
    return [round(lo + i * step, 8) for i in range(n + 1)]

def build_grid(args):
    ns      = [int(x) for x in args.N.split(',')]
    rs_vals = frange(args.rs_min,     args.rs_max,     args.rs_step)
    l_vals  = frange(args.lambda_min, args.lambda_max, args.lambda_step)
    om_min  = int(round(args.omega_min  * HARTREE_EV))
    om_max  = int(round(args.omega_max  * HARTREE_EV))
    om_step = max(1, int(round(args.omega_step * HARTREE_EV)))
    om_idxs = list(range(om_min, om_max + 1, om_step))
    ntwists = [int(x) for x in args.ntwist.split(',')]
    return [
        (N, rs, lref, om_idx, nt)
        for N      in ns
        for rs     in rs_vals
        for lref   in l_vals
        for om_idx in om_idxs
        for nt     in ntwists
    ]

# ---------------------------------------------------------------------------
# Input file writer
# ---------------------------------------------------------------------------

def make_template(path, N, rs, lambda_c, omega_c, kappa_ph, vext_v):
    s = N_SETTINGS[N]
    lines = [
        '&vmcinput',
        ' nelec={0}, rs={1:.6f}, photon=\'cavity\','.format(N, rs),
        ' omega_c={0:.10f}, lambda_c={1:.10f}, npol=1,'.format(omega_c, lambda_c),
        ' vext_v={0:.6f}, ncell={1}, ncut={2},'.format(vext_v, s['ncell'], s['ncut']),
        ' nblocks={0}, nsteps={1},'.format(s['nblocks'], s['nsteps']),
        ' ndecorr={0}, nequil={1},'.format(s['ndecorr'], s['nequil']),
        ' nopt=0, opt_jas=.false., use_bf=.false.,',
        ' kappa_ph={0:.6f}, corr_ref=.true.,'.format(kappa_ph),
        ' tune_tau=.true., acc_target=0.57, verbose=.false.',
        '/',
    ]
    with open(path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------
# The worker script embedded in each PBS job
# This runs ON THE COMPUTE NODE and is Python 3.4 compatible.
# ---------------------------------------------------------------------------

WORKER_SCRIPT = r'''#!/usr/bin/env python3
# Auto-generated by submit_sweep.py — do not edit.
# Runs on the compute node: compiles the Fortran, then runs all
# (twist x seed) workers for one grid point in parallel.
from __future__ import print_function
import concurrent.futures, math, os, re, subprocess, sys
from pathlib import Path

EXE_SRC  = sys.argv[1]   # path to .f90 source
JOB_DIR  = sys.argv[2]   # path to this grid point's output dir
NTWIST   = int(sys.argv[3])
SEEDS    = [int(x) for x in sys.argv[4].split(',')]
NCORES   = int(sys.argv[5])
SWEEP_CSV = sys.argv[6]  # path to sweep_results.csv
ANALYZER  = sys.argv[7]  # path to analyze_parallel.py

WORKER_KEYS = ('ntwist', 'twist_mode', 'theta', 'seed')
FLOAT = r'([+-]?[0-9.]+(?:[Ee][+-]?[0-9]+)?)'

# ── compile ──────────────────────────────────────────────────────────────────
exe = os.path.join(JOB_DIR, 'heg_pf_vmc')
print('Compiling {0} -> {1}'.format(EXE_SRC, exe), flush=True)
ret = subprocess.call([
    'gfortran', '-O2', '-o', exe, EXE_SRC, '-llapack', '-lblas'
])
if ret != 0:
    sys.exit('Compilation failed (exit {0})'.format(ret))
print('Compilation OK', flush=True)

# ── helpers ──────────────────────────────────────────────────────────────────
def mp_twist(index, nside):
    i1 = index % nside
    i2 = (index // nside) % nside
    i3 = index // (nside * nside)
    return tuple((i + 0.5) / nside - 0.5 for i in (i1, i2, i3))

def worker_seed(base, twist_idx):
    return base * 1000 + twist_idx

def strip_keys(text, keys):
    for key in keys:
        pat = re.compile(
            r'^\s*' + re.escape(key) + r'\s*=\s*[^\n/]*?,?\s*$\n?', re.I|re.M)
        text = pat.sub('', text)
        pat2 = re.compile(
            r'\b' + re.escape(key) +
            r'\s*=\s*(?:[-+0-9.eEdD]+\s*,\s*){0,2}[-+0-9.eEdD]+\s*,?', re.I)
        text = pat2.sub('', text)
    return text

def make_input(template_text, out_path, theta, seed):
    text = template_text.rstrip()
    if text.endswith('/'):
        text = text[:-1].rstrip()
    text = strip_keys(text, WORKER_KEYS).rstrip()
    overrides = (
        '\n ntwist=1,\n'
        ' twist_mode=1,\n'
        ' theta={0:.17g}, {1:.17g}, {2:.17g},\n'.format(*theta) +
        ' seed={0},\n'.format(seed)
    )
    Path(out_path).write_text(text + overrides + '/\n')

def parse_log(path):
    text = Path(path).read_text(errors='replace')
    m_ec = re.search(
        r'^#\s*E_c,el-ph /N\s*=\s*' + FLOAT + r'\s*\+/-\s*' + FLOAT,
        text, re.M)
    if not m_ec:
        return {'ok': False, 'error': 'No E_c,el-ph /N line'}
    m_acc  = re.search(r'^#\s*accept\s*=\s*' + FLOAT, text, re.M)
    m_tau  = re.search(r'\(tau\s*=\s*' + FLOAT, text)
    m_ess  = re.search(r'ESS / N\s*=\s*' + FLOAT, text)
    m_pt   = re.search(r'E_c,el-ph /N \(PT\)\s*=\s*' + FLOAT, text)
    m_kopt = re.search(r'^#KOPT\s+' + r'\s+'.join([FLOAT]*5), text, re.M)
    out = {
        'ok': True,
        'ec':        float(m_ec.group(1)),
        'ec_se':     float(m_ec.group(2)),
        'accept':    float(m_acc.group(1)) if m_acc else float('nan'),
        'tau':       float(m_tau.group(1)) if m_tau else float('nan'),
        'ess_ratio': float(m_ess.group(1)) if m_ess else float('nan'),
        'ec_pt':     float(m_pt.group(1))  if m_pt  else float('nan'),
        'kappa_opt': float('nan'), 'kappa_opt_se': float('nan'),
        'ec_opt':    float('nan'), 'ec_opt_se':    float('nan'),
    }
    if m_kopt:
        out.update(
            kappa_opt    = float(m_kopt.group(1)),
            kappa_opt_se = float(m_kopt.group(2)),
            ec_opt       = float(m_kopt.group(3)),
            ec_opt_se    = float(m_kopt.group(4)),
        )
    out['kscan'] = [
        tuple(float(x) for x in m.groups())
        for m in re.finditer(
            r'^#KSCAN\s+' + r'\s+'.join([FLOAT]*4), text, re.M)
    ]
    return out

def run_one(job):
    twist_idx, theta, base_seed, seed, template_text, exe_path, job_dir = job
    wdir    = os.path.join(job_dir,
                           'twist_{0:04d}'.format(twist_idx),
                           'seed_{0}'.format(base_seed))
    os.makedirs(wdir, exist_ok=True)
    infile  = os.path.join(wdir, 'input.in')
    outfile = os.path.join(wdir, 'run.out')
    # Resume
    if os.path.exists(outfile):
        parsed = parse_log(outfile)
        if parsed['ok']:
            return twist_idx, theta, base_seed, seed, 'SKIP', parsed
    make_input(template_text, infile, theta, seed)
    try:
        with open(outfile, 'w') as fh, open(infile, 'r') as fin:
            p = subprocess.run([exe_path], stdin=fin,
                               stdout=fh, stderr=subprocess.STDOUT)
        parsed = parse_log(outfile)
        if p.returncode != 0:
            return twist_idx, theta, base_seed, seed, 'FAIL', \
                   {'ok': False, 'error': 'exit {0}'.format(p.returncode)}
        return twist_idx, theta, base_seed, seed, 'DONE', parsed
    except Exception as exc:
        return twist_idx, theta, base_seed, seed, 'FAIL', \
               {'ok': False, 'error': str(exc)}

# ── build worker list ─────────────────────────────────────────────────────────
nside = int(round(NTWIST ** (1.0/3)))
template_text = Path(os.path.join(JOB_DIR, 'run.in')).read_text()

workers = []
for ti in range(1, NTWIST + 1):
    theta = mp_twist(ti - 1, nside)
    for base in SEEDS:
        seed = worker_seed(base, ti)
        workers.append((ti, theta, base, seed, template_text, exe, JOB_DIR))

print('Running {0} workers on {1} cores'.format(len(workers), NCORES),
      flush=True)

# ── execute ───────────────────────────────────────────────────────────────────
rows = []
with concurrent.futures.ProcessPoolExecutor(max_workers=NCORES) as pool:
    futs = {pool.submit(run_one, w): w for w in workers}
    for fut in concurrent.futures.as_completed(futs):
        ti, th, base, seed, status, parsed = fut.result()
        rows.append((ti, th, base, seed, status, parsed))
        ok_str = ('Ec/N={0:+.8e} SE={1:.3e} acc={2:.3f}'.format(
            parsed['ec'], parsed['ec_se'], parsed['accept'])
            if parsed.get('ok') else 'ERROR={0}'.format(parsed.get('error')))
        print('twist={0:3d} seed={1} {2}  {3}'.format(
            ti, base, status, ok_str), flush=True)

# ── write raw_results.csv ─────────────────────────────────────────────────────
csv_path = os.path.join(JOB_DIR, 'raw_results.csv')
with open(csv_path, 'w') as f:
    f.write('twist,theta_x,theta_y,theta_z,seed,worker_seed,status,'
            'ec_per_electron,ec_se,acceptance,tau,ess_ratio,ec_pt,'
            'kappa_opt,kappa_opt_se,ec_opt,ec_opt_se\n')
    for ti, th, base, seed, status, p in sorted(rows, key=lambda r:(r[0],r[2])):
        if p.get('ok'):
            f.write(('{0},{1:.17g},{2:.17g},{3:.17g},{4},{5},{6},'
                     '{7:.12e},{8:.12e},{9:.8f},{10:.8f},{11:.8f},'
                     '{12:.12e},{13:.8f},{14:.8f},{15:.12e},{16:.12e}\n').format(
                ti, th[0], th[1], th[2], base, seed, status,
                p['ec'], p['ec_se'], p['accept'], p['tau'], p['ess_ratio'],
                p['ec_pt'], p['kappa_opt'], p['kappa_opt_se'],
                p['ec_opt'], p['ec_opt_se']))
        else:
            f.write('{0},{1:.17g},{2:.17g},{3:.17g},{4},{5},{6},,,,,,,,,,\n'.format(
                ti, th[0], th[1], th[2], base, seed, status))

ks_path = os.path.join(JOB_DIR, 'kappa_scan.csv')
with open(ks_path, 'w') as f:
    f.write('twist,seed,kappa,ec_per_electron,ec_se,ess_ratio\n')
    for ti, th, base, seed, status, p in sorted(rows, key=lambda r:(r[0],r[2])):
        for k, ec, se, ess in p.get('kscan', []):
            f.write('{0},{1},{2:.6f},{3:.12e},{4:.12e},{5:.8f}\n'.format(
                ti, base, k, ec, se, ess))

print('raw_results.csv written.', flush=True)

# ── run analyze_parallel.py ───────────────────────────────────────────────────
summary_path = os.path.join(JOB_DIR, 'summary.txt')
with open(summary_path, 'w') as fout:
    subprocess.call([sys.executable, ANALYZER, csv_path],
                    stdout=fout, stderr=subprocess.STDOUT)
print('summary.txt written.', flush=True)

# ── extract E_c and append to sweep_results.csv (with lock) ──────────────────
def extract_ec(summary_path):
    try:
        text = open(summary_path).read()
    except IOError:
        return float('nan'), float('nan')
    for pattern in [
        r'#\s*-+\s*E_c/N at kappa\*.*?-+\s*\n',
        r'#\s*-+\s*E_c/N at the input kappa_ph.*?-+\s*\n',
    ]:
        mm = re.search(pattern + r'(?:.*\n)*?#\s*MEAN\s*=\s*([+-]?\S+)', text, re.I)
        ms = re.search(pattern + r'(?:.*\n)*?#\s*SE \(across seeds\)\s*=\s*(\S+)', text, re.I)
        if mm:
            try:
                return float(mm.group(1)), (float(ms.group(1)) if ms else float('nan'))
            except ValueError:
                pass
    return float('nan'), float('nan')

ec, ec_se = extract_ec(summary_path)

# Read metadata from a sidecar file the PBS script wrote
meta_path = os.path.join(JOB_DIR, 'meta.txt')
meta = {}
if os.path.exists(meta_path):
    for line in open(meta_path):
        k, _, v = line.strip().partition('=')
        meta[k.strip()] = v.strip()

row = ('{N},{rs},{lref},{lambda_c},{omega_c},{om_idx},{ntwist},'
       '{kappa_ph},{vext_v},{omega_pl},{nseeds},'
       '{ec:.8e},{ec_se:.8e},1\n').format(
    ec=ec, ec_se=ec_se, **meta)

# File lock: spin on a lockfile, write, release
lock_path = SWEEP_CSV + '.lock'
for attempt in range(600):          # wait up to 60 s
    try:
        fd = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        os.close(fd)
        break
    except OSError:
        import time; time.sleep(0.1)
else:
    print('WARNING: could not acquire lock; appending anyway', flush=True)

try:
    with open(SWEEP_CSV, 'a') as f:
        f.write(row)
finally:
    try:
        os.remove(lock_path)
    except OSError:
        pass

print('Appended to sweep_results.csv: ec={0:.6e} +/- {1:.2e}'.format(ec, ec_se),
      flush=True)
print('Job complete.', flush=True)
'''

# ---------------------------------------------------------------------------
# PBS job script writer
# ---------------------------------------------------------------------------

def write_pbs(pbs_path, worker_script_path, tag, job_dir,
              src_path, analyzer_path, sweep_csv,
              seeds, ntwist, ncores,
              queue, walltime, meta):
    seed_str = ','.join(str(s) for s in seeds)
    wt_line  = '#PBS -l walltime={0}'.format(walltime) if walltime else ''

    lines = [
        '#!/bin/bash',
        '#PBS -N vmc_{0}'.format(tag[:15]),   # PBS name limit ~15 chars
        '#PBS -q {0}'.format(queue),
        '#PBS -l nodes=1:ppn={0}'.format(ncores),
        '#PBS -l mem=4gb',
        wt_line,
        '#PBS -j oe',
        '#PBS -o {0}/pbs.log'.format(job_dir),
        '',
        'set -e',
        'echo "Job $PBS_JOBID starting on $(hostname) at $(date)"',
        '',
        '# Use python3 on the node',
        'PYTHON=$(which python3)',
        '',
        'exec $PYTHON "{worker}" \\'.format(worker=worker_script_path),
        '     "{src}" \\'.format(src=src_path),
        '     "{jd}" \\'.format(jd=job_dir),
        '     {nt} \\'.format(nt=ntwist),
        '     "{seeds}" \\'.format(seeds=seed_str),
        '     {nc} \\'.format(nc=ncores),
        '     "{csv}" \\'.format(csv=sweep_csv),
        '     "{az}"'.format(az=analyzer_path),
        '',
        'echo "Job $PBS_JOBID done at $(date)"',
    ]
    with open(pbs_path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description='Generate and submit TORQUE jobs for the VMC sweep.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    # Runtime
    ap.add_argument('--outdir',   default='./results/sweep')
    ap.add_argument('--src',      default='./heg_pf_vmc_accuracy_v5.f90',
                    help='Fortran source file')
    ap.add_argument('--analyzer', default='./analyze_parallel.py',
                    help='Path to analyze_parallel.py')
    ap.add_argument('--queue',    default='normal',
                    help='PBS queue  [normal]')
    ap.add_argument('--ppn',      type=int, default=6,
                    help='Cores per node (ppn)  [6]')
    ap.add_argument('--walltime', default='',
                    help='Walltime HH:MM:SS (blank = no limit)')
    ap.add_argument('--nseeds',   type=int, default=3,
                    help='Number of seeds (1-10)  [3]')
    ap.add_argument('--kappa-ph', type=float, default=KAPPA_PH_DEFAULT)
    ap.add_argument('--dry-run',  action='store_true',
                    help='Write scripts but do not qsub')
    ap.add_argument('--vext-alpha', type=float, default=VEXT_ALPHA_DEFAULT)
    ap.add_argument('--vext-max',   type=float, default=VEXT_MAX_DEFAULT)

    # Grid
    ap.add_argument('--N',           default='16,54,128')
    ap.add_argument('--rs-min',      type=float, default=1.0)
    ap.add_argument('--rs-max',      type=float, default=10.0)
    ap.add_argument('--rs-step',     type=float, default=0.5)
    ap.add_argument('--lambda-min',  type=float, default=0.10)
    ap.add_argument('--lambda-max',  type=float, default=1.50)
    ap.add_argument('--lambda-step', type=float, default=0.10)
    ap.add_argument('--omega-min',   type=float, default=1.0/HARTREE_EV)
    ap.add_argument('--omega-max',   type=float, default=10.0/HARTREE_EV)
    ap.add_argument('--omega-step',  type=float, default=1.0/HARTREE_EV)
    ap.add_argument('--ntwist',      default='1,8,27')

    args = ap.parse_args()

    if not 1 <= args.nseeds <= len(SEED_POOL):
        ap.error('--nseeds must be 1-{0}'.format(len(SEED_POOL)))

    seeds = SEED_POOL[:args.nseeds]
    grid  = build_grid(args)

    # Resolve absolute paths
    outdir   = os.path.abspath(args.outdir)
    src_path = os.path.abspath(args.src)
    az_path  = os.path.abspath(args.analyzer)

    if not os.path.exists(src_path):
        sys.exit('Fortran source not found: ' + src_path)
    if not os.path.exists(az_path):
        sys.exit('analyze_parallel.py not found: ' + az_path)

    # Directory layout
    jobs_dir   = os.path.join(outdir, 'jobs')
    os.makedirs(jobs_dir, exist_ok=True)

    # Write the embedded worker script once into outdir
    worker_script_path = os.path.join(outdir, 'jobs', '_worker.py')
    with open(worker_script_path, 'w') as fh:
        fh.write(WORKER_SCRIPT)

    # Initialise sweep_results.csv header if needed
    sweep_csv = os.path.join(outdir, 'sweep_results.csv')
    if not os.path.exists(sweep_csv):
        with open(sweep_csv, 'w') as fh:
            fh.write('N,rs,lambda_ref,lambda_N,omega_c,om_index,ntwist,'
                     'kappa_ph,vext_v,omega_pl,nseeds,'
                     'ec,ec_se,run_ok\n')

    # Determine which grid points are already complete (resume)
    completed = set()
    if os.path.exists(sweep_csv):
        with open(sweep_csv) as fh:
            for line in fh:
                parts = line.strip().split(',')
                if len(parts) >= 14 and parts[13] == '1':
                    # Key: N,rs,lref,om_idx,ntwist — enough to identify
                    try:
                        key = (int(parts[0]),
                               float(parts[1]),
                               float(parts[2]),
                               int(parts[5]),
                               int(parts[6]))
                        completed.add(key)
                    except (ValueError, IndexError):
                        pass

    print('# Grid points total : {0}'.format(len(grid)))
    print('# Already complete  : {0}'.format(len(completed)))
    print('# To submit         : {0}'.format(len(grid) - len(completed)))
    print('# Queue             : {0}'.format(args.queue))
    print('# Cores per node    : {0}'.format(args.ppn))
    print('# Seeds ({0})         : {1}'.format(args.nseeds, seeds))
    print('# kappa_ph          : {0}'.format(args.kappa_ph))
    print('# Dry run           : {0}'.format(args.dry_run))
    print('')

    submitted = 0
    skipped   = 0

    for N, rs, lref, om_idx, ntwist in grid:
        key       = (N, rs, lref, om_idx, ntwist)
        if key in completed:
            skipped += 1
            continue

        lambda_c        = lambda_for_N(lref, N)
        omega_c         = om_idx / HARTREE_EV
        omega_pl        = plasmon_energy(rs)
        vext_v, clamped = vext_for_rs(rs, args.vext_alpha, args.vext_max)
        tag             = job_tag(N, rs, lref, om_idx, ntwist)
        job_dir         = os.path.join(outdir, tag)

        if clamped:
            print('WARNING: {0}  vext_v capped at {1:.2f} Ha'.format(
                tag, args.vext_max))

        os.makedirs(job_dir, exist_ok=True)

        # Input template
        make_template(
            os.path.join(job_dir, 'run.in'),
            N, rs, lambda_c, omega_c, args.kappa_ph, vext_v)

        # Metadata sidecar — read by the worker to build the CSV row
        meta_path = os.path.join(job_dir, 'meta.txt')
        with open(meta_path, 'w') as fh:
            fh.write('N={0}\n'.format(N))
            fh.write('rs={0:.4f}\n'.format(rs))
            fh.write('lref={0:.4f}\n'.format(lref))
            fh.write('lambda_c={0:.6f}\n'.format(lambda_c))
            fh.write('omega_c={0:.8f}\n'.format(omega_c))
            fh.write('om_idx={0}\n'.format(om_idx))
            fh.write('ntwist={0}\n'.format(ntwist))
            fh.write('kappa_ph={0:.4f}\n'.format(args.kappa_ph))
            fh.write('vext_v={0:.6f}\n'.format(vext_v))
            fh.write('omega_pl={0:.6f}\n'.format(omega_pl))
            fh.write('nseeds={0}\n'.format(args.nseeds))

        # PBS script
        pbs_path = os.path.join(jobs_dir, '{0}.pbs'.format(tag))
        write_pbs(
            pbs_path        = pbs_path,
            worker_script_path = worker_script_path,
            tag             = tag,
            job_dir         = job_dir,
            src_path        = src_path,
            analyzer_path   = az_path,
            sweep_csv       = sweep_csv,
            seeds           = seeds,
            ntwist          = ntwist,
            ncores          = args.ppn,
            queue           = args.queue,
            walltime        = args.walltime,
            meta            = None,
        )

        if args.dry_run:
            print('DRY-RUN: would submit {0}'.format(pbs_path))
        else:
            try:
                result = subprocess.check_output(
                    ['qsub', pbs_path],
                    stderr=subprocess.STDOUT,
                ).decode().strip()
                print('Submitted {0} -> {1}'.format(tag, result))
                submitted += 1
            except subprocess.CalledProcessError as e:
                print('ERROR submitting {0}: {1}'.format(
                    tag, e.output.decode().strip()))

    print('')
    print('Done.  Submitted: {0}  Skipped (already complete): {1}'.format(
        submitted, skipped))
    if args.dry_run:
        print('(Dry run — nothing was submitted.)')
    print('Monitor with:  qstat -u {0}'.format(
        os.environ.get('USER', 'yourusername')))
    print('Results:       {0}'.format(sweep_csv))


if __name__ == '__main__':
    main()
