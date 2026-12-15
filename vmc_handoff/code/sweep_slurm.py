#!/usr/bin/env python3
"""
sweep_slurm.py  --  multi-node SLURM version of run_production_sweep.py
=======================================================================
Same physics, grid, lambda(N) / vext_v(rs) conventions, fixed kappa_ph, seeds and
sweep_results.csv format as run_production_sweep.py.

FILE-QUOTA-FRIENDLY DESIGN (scratch quota: 250,000 files)
---------------------------------------------------------
  * A grid point is owned by ONE array task (= one node); all its twist x seed workers
    run on that node, with their raw output in node-local $TMPDIR (not counted on scratch).
  * When a grid point finishes, only 4 files + 1 directory are written to --outdir:
        raw_results.csv, kappa_scan.csv, summary.txt, outputs.tar.gz
    (outputs.tar.gz holds every worker's run.out/input.in and run.in for provenance).
  * => about 5 inodes per grid point, independent of the number of twists and seeds.

Workflow
--------
  submit : build the grid, write config.json + run_array.sbatch, call sbatch
  worker : (internal) runs inside each array task
Load balance: grid points are sorted by cost (N^3 x ntwist) and dealt round-robin to
the tasks.  Tasks stop STARTING new grid points --stop-margin minutes before walltime,
so little work is lost; rerun the same command to resume (done points are skipped).

Real-time logs
--------------
  <outdir>/sweep.log                     combined, timestamped, all tasks
  <outdir>/logs/sweep_<job>_<task>.log   per-task SLURM stdout
      tail -f $SCRATCH/sweep/sweep.log
"""
import argparse
import concurrent.futures as cf
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

N_REF = 54
HARTREE_EV = 27.2
VEXT_ALPHA_DEFAULT = 0.30 / math.sqrt(3.0 / 4.0 ** 3)
SEED_POOL = [101, 202, 303, 404, 505, 606, 707, 808, 909, 1010]
N_SETTINGS = {
    16:  dict(ncell=2, ncut=6,  nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
    54:  dict(ncell=3, ncut=9,  nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
    128: dict(ncell=4, ncut=12, nblocks=40, nsteps=200, ndecorr=6, nequil=3000),
}
WORKER_KEYS = ('ntwist', 'twist_mode', 'theta', 'seed')
FLOAT = r'([+-]?[0-9.]+(?:[Ee][+-]?[0-9]+)?)'
CSV_HEADER = ('N,rs,lambda_ref,lambda_N,omega_c,om_index,ntwist,kappa_ph,vext_v,'
              'omega_pl,nseeds,ec,ec_se,run_ok\n')
FILES_PER_POINT = 5          # 4 files + 1 directory


# --------------------------------------------------------------------------
# physics / formatting helpers
# --------------------------------------------------------------------------
def lambda_for_N(lref, N):
    return lref * math.sqrt(N_REF / N)


def plasmon_energy(rs):
    return math.sqrt(3.0 / rs ** 3)


def vext_for_rs(rs, alpha, vmax):
    v = alpha * plasmon_energy(rs)
    return (vmax, True) if v > vmax else (v, False)


def mp_twist(index, nside):
    i1, i2, i3 = index % nside, (index // nside) % nside, index // (nside * nside)
    return tuple((i + 0.5) / nside - 0.5 for i in (i1, i2, i3))


def worker_seed(base, twist_idx):
    return base * 1000 + twist_idx


def fmt(x, d=4):
    return f'{x:.{d}f}'.rstrip('0').rstrip('.')


def job_tag(N, rs, lref, om_idx, nt):
    return f'N{N}_rs{fmt(rs)}_lref{fmt(lref)}__om{om_idx:02d}_T{nt}'


def frange(lo, hi, step):
    return [round(lo + i * step, 8) for i in range(round((hi - lo) / step) + 1)]


def build_grid(a):
    ns = [int(x) for x in a.N.split(',')]
    om = range(round(a.omega_min * HARTREE_EV), round(a.omega_max * HARTREE_EV) + 1,
               max(1, round(a.omega_step * HARTREE_EV)))
    nts = [int(x) for x in a.ntwist.split(',')]
    return [[N, rs, l, o, nt] for N in ns
            for rs in frange(a.rs_min, a.rs_max, a.rs_step)
            for l in frange(a.lambda_min, a.lambda_max, a.lambda_step)
            for o in om for nt in nts]


def parse_time(s):
    """SLURM 'HH:MM:SS' or 'D-HH:MM:SS' -> seconds."""
    days = 0
    if '-' in s:
        d, s = s.split('-', 1)
        days = int(d)
    h, m, sec = ([0, 0, 0] + [int(x) for x in s.split(':')])[-3:]
    return ((days * 24 + h) * 60 + m) * 60 + sec


def stamp():
    return time.strftime('%Y-%m-%d %H:%M:%S')


# --------------------------------------------------------------------------
# input files / output parsing
# --------------------------------------------------------------------------
def template_text(N, rs, lambda_c, omega_c, kappa_ph, vext_v):
    s = N_SETTINGS[N]
    return '\n'.join([
        '&vmcinput',
        f" nelec={N}, rs={rs:.6f}, photon='cavity',",
        f' omega_c={omega_c:.10f}, lambda_c={lambda_c:.10f}, npol=1,',
        f" vext_v={vext_v:.6f}, ncell={s['ncell']}, ncut={s['ncut']},",
        f" nblocks={s['nblocks']}, nsteps={s['nsteps']},",
        f" ndecorr={s['ndecorr']}, nequil={s['nequil']},",
        ' nopt=0, opt_jas=.false., use_bf=.false.,',
        f' kappa_ph={kappa_ph:.6f}, corr_ref=.true.,',
        " tune_tau=.true., acc_target=0.57, verbose=.false.",
        '/', ''])


def strip_keys(text, keys):
    for key in keys:
        text = re.sub(r'^\s*' + re.escape(key) + r'\s*=\s*[^\n/]*?,?\s*$\n?', '',
                      text, flags=re.I | re.M)
        text = re.sub(r'\b' + re.escape(key) +
                      r'\s*=\s*(?:[-+0-9.eEdD]+\s*,\s*){0,2}[-+0-9.eEdD]+\s*,?',
                      '', text, flags=re.I)
    return text


def make_worker_input(tmpl, out, theta, seed):
    text = tmpl.rstrip()
    if text.endswith('/'):
        text = text[:-1].rstrip()
    text = strip_keys(text, WORKER_KEYS).rstrip()
    Path(out).write_text(text + '\n ntwist=1,\n twist_mode=1,\n'
                         ' theta=%.17g, %.17g, %.17g,\n' % theta +
                         ' seed=%d,\n/\n' % seed)


def parse_log(path):
    text = Path(path).read_text(errors='replace')
    m = re.search(r'^#\s*E_c,el-ph /N\s*=\s*' + FLOAT + r'\s*\+/-\s*' + FLOAT, text, re.M)
    if not m:
        return {'ok': False, 'error': 'No E_c,el-ph /N line found'}
    g = lambda pat: (lambda mm: float(mm.group(1)) if mm else math.nan)(re.search(pat, text, re.M))
    out = {'ok': True, 'ec': float(m.group(1)), 'ec_se': float(m.group(2)),
           'accept': g(r'^#\s*accept\s*=\s*' + FLOAT), 'tau': g(r'\(tau\s*=\s*' + FLOAT),
           'ess_ratio': g(r'ESS / N\s*=\s*' + FLOAT),
           'ec_pt': g(r'E_c,el-ph /N \(PT\)\s*=\s*' + FLOAT),
           'kappa_opt': math.nan, 'kappa_opt_se': math.nan,
           'ec_opt': math.nan, 'ec_opt_se': math.nan}
    k = re.search(r'^#KOPT\s+' + r'\s+'.join([FLOAT] * 5), text, re.M)
    if k:
        out.update(kappa_opt=float(k.group(1)), kappa_opt_se=float(k.group(2)),
                   ec_opt=float(k.group(3)), ec_opt_se=float(k.group(4)))
    out['kscan'] = [tuple(float(x) for x in mm.groups()) for mm in
                    re.finditer(r'^#KSCAN\s+' + r'\s+'.join([FLOAT] * 4), text, re.M)]
    return out


# --------------------------------------------------------------------------
# logging
# --------------------------------------------------------------------------
_LOGFILE = None
_TASK = '-'


def log(msg):
    line = f'{stamp()} [task {_TASK}] {msg}'
    print(line, flush=True)
    if _LOGFILE:
        try:
            with open(_LOGFILE, 'a', buffering=1) as fh:
                fh.write(line + '\n')
        except OSError:
            pass


# --------------------------------------------------------------------------
# CSV bookkeeping
# --------------------------------------------------------------------------
def load_completed(csv_path):
    done = set()
    if os.path.exists(csv_path):
        for line in open(csv_path):
            p = line.strip().split(',')
            if len(p) >= 14 and p[13] == '1':
                try:
                    done.add((int(p[0]), float(p[1]), float(p[2]), int(p[5]), int(p[6])))
                except ValueError:
                    pass
    return done


def acquire_lock(path, timeout=120):
    t0 = time.time()
    while True:
        try:
            os.close(os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
            return True
        except FileExistsError:
            if time.time() - t0 > timeout:
                try:
                    os.remove(path)          # stale lock from a killed task
                except OSError:
                    pass
                t0 = time.time()
            time.sleep(0.2)


def gp_params(cfg, gp):
    N, rs, lref, om_idx, nt = gp
    vext, _ = vext_for_rs(rs, cfg['vext_alpha'], cfg['vext_max'])
    return dict(lambda_c=lambda_for_N(lref, N), omega_c=om_idx / HARTREE_EV,
                omega_pl=plasmon_energy(rs), vext=vext)


def extract_ec(summary):
    try:
        text = Path(summary).read_text(errors='replace')
    except OSError:
        return math.nan, math.nan
    for head in (r'#\s*-+\s*E_c/N at kappa\*.*?-+\s*\n',
                 r'#\s*-+\s*E_c/N at the input kappa_ph.*?-+\s*\n'):
        m = re.search(head + r'(?:.*\n)*?#\s*MEAN\s*=\s*([+-]?\S+)', text, re.I)
        s = re.search(head + r'(?:.*\n)*?#\s*SE \(across seeds\)\s*=\s*(\S+)', text, re.I)
        if m:
            try:
                return float(m.group(1)), (float(s.group(1)) if s else math.nan)
            except ValueError:
                pass
    return math.nan, math.nan


def finalize_gp(cfg, gp, info, work):
    """All workers of one grid point are done: write results, archive, analyse, record."""
    outdir = Path(cfg['outdir'])
    tag = job_tag(*gp)
    jd = outdir / tag
    jd.mkdir(parents=True, exist_ok=True)
    rows = sorted(info['rows'], key=lambda r: (r[0], r[2]))
    with open(jd / 'raw_results.csv', 'w') as f:
        f.write('twist,theta_x,theta_y,theta_z,seed,worker_seed,status,ec_per_electron,'
                'ec_se,acceptance,tau,ess_ratio,ec_pt,kappa_opt,kappa_opt_se,ec_opt,ec_opt_se\n')
        for t, th, b, sd, st, p in rows:
            f.write(f'{t},{th[0]:.17g},{th[1]:.17g},{th[2]:.17g},{b},{sd},{st},'
                    f'{p["ec"]:.12e},{p["ec_se"]:.12e},{p["accept"]:.8f},{p["tau"]:.8f},'
                    f'{p["ess_ratio"]:.8f},{p["ec_pt"]:.12e},{p["kappa_opt"]:.8f},'
                    f'{p["kappa_opt_se"]:.8f},{p["ec_opt"]:.12e},{p["ec_opt_se"]:.12e}\n')
    with open(jd / 'kappa_scan.csv', 'w') as f:
        f.write('twist,seed,kappa,ec_per_electron,ec_se,ess_ratio\n')
        for t, th, b, sd, st, p in rows:
            for k, ec, se, ess in p.get('kscan', []):
                f.write(f'{t},{b},{k:.6f},{ec:.12e},{se:.12e},{ess:.8f}\n')
    with tarfile.open(jd / 'outputs.tar.gz', 'w:gz') as tf:
        tf.add(str(work / tag), arcname='workers')
        data = info['tmpl'].encode()
        ti = tarfile.TarInfo('run.in')
        ti.size = len(data)
        tf.addfile(ti, io.BytesIO(data))
    with open(jd / 'summary.txt', 'w') as fout:
        subprocess.run([sys.executable, cfg['analyzer'], str(jd / 'raw_results.csv')],
                       stdout=fout, stderr=subprocess.STDOUT)
    ec, se = extract_ec(jd / 'summary.txt')
    if math.isnan(ec):
        log(f'WARNING {tag}: could not extract E_c from summary.txt (see {jd}/summary.txt); '
            f'left pending')
        return False
    P = gp_params(cfg, gp)
    csv_path = outdir / 'sweep_results.csv'
    lock = str(csv_path) + '.lock'
    acquire_lock(lock)
    try:
        with open(csv_path, 'a') as f:
            f.write(f'{gp[0]},{gp[1]:.4f},{gp[2]:.4f},{P["lambda_c"]:.6f},{P["omega_c"]:.8f},'
                    f'{gp[3]},{gp[4]},{cfg["kappa_ph"]:.4f},{P["vext"]:.6f},{P["omega_pl"]:.6f},'
                    f'{len(cfg["seeds"])},{ec:.8e},{se:.8e},1\n')
    finally:
        os.remove(lock)
    log(f'>>> {tag}  E_c/N = {ec:.6e} +/- {se:.2e}')
    return True


# --------------------------------------------------------------------------
# worker mode
# --------------------------------------------------------------------------
def run_one(job):
    gp, t, theta, base, seed, tmpl, exe, wdir = job
    wd = Path(wdir)
    wd.mkdir(parents=True, exist_ok=True)
    infile, out = wd / 'input.in', wd / 'run.out'
    make_worker_input(tmpl, infile, theta, seed)
    t0 = time.time()
    try:
        with open(out, 'w') as fh, open(infile) as fin:
            r = subprocess.run([exe], stdin=fin, stdout=fh, stderr=subprocess.STDOUT,
                                 cwd=str(wd))   # code writes gr.dat/sk.dat/nph.dat to its cwd
        p = parse_log(out)
        if r.returncode != 0 or not p['ok']:
            return gp, t, theta, base, seed, 'FAIL', {'ok': False, 'error': f'exit {r.returncode}'}
        p['wall'] = time.time() - t0
        return gp, t, theta, base, seed, 'DONE', p
    except Exception as exc:
        return gp, t, theta, base, seed, 'FAIL', {'ok': False, 'error': str(exc)}


def mode_worker(cfg):
    global _LOGFILE, _TASK
    outdir = Path(cfg['outdir'])
    _LOGFILE = str(outdir / 'sweep.log')
    tid = int(os.environ.get('SLURM_ARRAY_TASK_ID', '0'))
    ntasks = cfg['ntasks']
    _TASK = f'{tid}/{ntasks}'
    exe = os.environ.get('VMC_EXE', cfg['exe'])
    ncores = int(os.environ.get('SLURM_CPUS_PER_TASK', 0)) or len(os.sched_getaffinity(0))
    work = Path(os.environ.get('TMPDIR', '/tmp')) / f'work_{os.environ.get("SLURM_JOB_ID", "x")}_{tid}'
    work.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    deadline = t_start + cfg['walltime_s'] - cfg['stop_margin_s']
    log(f'host={os.uname().nodename} cores={ncores} exe={exe} work={work} '
        f'jobid={os.environ.get("SLURM_JOB_ID", "-")}')

    # Ownership is fixed by config.json (the pending list at submit time): grid points are
    # sorted by cost and dealt round-robin, independent of how far other tasks have got.
    ordered = sorted((tuple(g) for g in cfg['grid']),
                     key=lambda g: (-(g[0] ** 3 * g[4]), job_tag(*g)))
    completed = load_completed(outdir / 'sweep_results.csv')
    mine = [g for g in ordered[tid::ntasks] if g not in completed]
    nw = sum(g[4] for g in mine) * len(cfg['seeds'])
    log(f'{len(ordered)} grid points in this submission; this task owns {len(mine)} '
        f'({nw} workers). New grid points stop starting {cfg["stop_margin_s"] // 60} min '
        f'before walltime.')

    gp_info = {}
    started = [0]

    def job_stream():
        for gp in mine:
            if time.time() > deadline:
                log(f'deadline reached: not starting remaining {len(mine) - started[0]} '
                    f'grid points (rerun the submit command to continue)')
                return
            P = gp_params(cfg, gp)
            tmpl = template_text(gp[0], gp[1], P['lambda_c'], P['omega_c'],
                                 cfg['kappa_ph'], P['vext'])
            tag = job_tag(*gp)
            gp_info[gp] = dict(tmpl=tmpl, total=gp[4] * len(cfg['seeds']),
                               rows=[], failed=0, returned=0)
            started[0] += 1
            nside = round(gp[4] ** (1 / 3))
            for t in range(1, gp[4] + 1):
                th = mp_twist(t - 1, nside)
                for b in cfg['seeds']:
                    yield (gp, t, th, b, worker_seed(b, t), tmpl, exe,
                           str(work / tag / f'twist_{t:04d}' / f'seed_{b}'))

    stream = job_stream()
    inflight, exhausted = set(), [False]
    n_ret = n_fail = n_gp = 0

    with cf.ProcessPoolExecutor(max_workers=ncores) as pool:
        def top_up():
            while not exhausted[0] and len(inflight) < ncores * 2:
                try:
                    job = next(stream)
                except StopIteration:
                    exhausted[0] = True
                    return
                inflight.add(pool.submit(run_one, job))

        top_up()
        while inflight:
            fin, _ = cf.wait(inflight, return_when=cf.FIRST_COMPLETED)
            for fut in fin:
                inflight.discard(fut)
                gp, t, th, b, sd, status, p = fut.result()
                info = gp_info[gp]
                tag = job_tag(*gp)
                info['returned'] += 1
                n_ret += 1
                if status == 'FAIL':
                    info['failed'] += 1
                    n_fail += 1
                    log(f'FAIL {tag} twist={t} seed={b}: {p.get("error")}')
                else:
                    info['rows'].append((t, th, b, sd, status, p))
                if n_ret % 100 == 0:
                    log(f'progress: {n_ret} workers returned ({n_fail} failed), '
                        f'{n_gp} grid points done, {(time.time() - t_start) / 3600:.2f} h elapsed')
                if info['returned'] == info['total']:
                    if info['failed'] == 0:
                        n_gp += finalize_gp(cfg, gp, info, work)
                    else:
                        log(f'{tag}: {info["failed"]} worker(s) failed; grid point left pending')
                    shutil.rmtree(work / tag, ignore_errors=True)
                    del gp_info[gp]
            top_up()
    shutil.rmtree(work, ignore_errors=True)
    log(f'task finished: {n_gp} grid points completed, {n_ret} workers run, {n_fail} failed, '
        f'{(time.time() - t_start) / 3600:.2f} h')


# --------------------------------------------------------------------------
# submit mode
# --------------------------------------------------------------------------
def mode_submit(a):
    outdir = Path(a.outdir).resolve()
    grid = build_grid(a)
    seeds = SEED_POOL[:a.nseeds]
    completed = load_completed(outdir / 'sweep_results.csv')
    pending = [g for g in grid if tuple(g) not in completed]
    nworkers = sum(g[4] for g in pending) * len(seeds)
    wall_s = parse_time(a.time)
    hrs = wall_s / 3600
    print(f'# grid points: {len(grid)} total, {len(grid) - len(pending)} done, {len(pending)} pending')
    print(f'# workers to run: {nworkers}   seeds: {seeds}   kappa_ph: {a.kappa_ph}')
    print(f'# nodes (array tasks): {a.nodes} x {a.cores_per_node} cores '
          f'= {a.nodes * a.cores_per_node} concurrent workers')
    nfiles = FILES_PER_POINT * len(pending) + 20 * a.nodes + 20
    print(f'# estimated files created on scratch: ~{nfiles:,}   (quota 250,000)')
    if nfiles > 200_000:
        print('# WARNING: close to the 250,000-file quota; split the sweep into several --outdir runs')
    if hrs > 72:
        print('# WARNING: ACES cpu queue max walltime is 3 days (72:00:00)')
    if a.cores_per_node > 96:
        print('# WARNING: ACES cpu nodes have 96 cores')
    if a.nodes > 40:
        print(f'# WARNING: max 40 running jobs per user on ACES; only 40 of the {a.nodes} '
              f'array tasks run at once, the rest wait')
    if a.stop_margin * 60 >= wall_s:
        print('# WARNING: --stop-margin >= walltime; tasks would start nothing')
    print(f'# estimated SU if every task uses its full walltime: '
          f'{a.nodes * a.cores_per_node * hrs:,.0f}  (1 SU = 1 core-hour)')
    capped = sorted({g[1] for g in pending if vext_for_rs(g[1], a.vext_alpha, a.vext_max)[1]})
    if capped:
        print(f'# NOTE: vext_v capped at {a.vext_max} Ha for rs = {capped}')
    if a.dry_run:
        print('# dry run: nothing written or submitted')
        return
    for p in (outdir, outdir / 'logs'):
        p.mkdir(parents=True, exist_ok=True)
    if not (outdir / 'sweep_results.csv').exists():
        (outdir / 'sweep_results.csv').write_text(CSV_HEADER)
    src, analyzer = Path(a.src).resolve(), Path(a.analyzer).resolve()
    for f in (src, analyzer):
        if not f.exists():
            sys.exit(f'not found: {f}')
    me = Path(__file__).resolve()
    cfg = dict(outdir=str(outdir), grid=[list(g) for g in pending], seeds=seeds, kappa_ph=a.kappa_ph,
               vext_alpha=a.vext_alpha, vext_max=a.vext_max, ntasks=a.nodes,
               analyzer=str(analyzer), exe=str(outdir / 'bin' / 'heg_pf_vmc'),
               walltime_s=wall_s, stop_margin_s=int(a.stop_margin * 60),
               n_settings={str(k): v for k, v in N_SETTINGS.items()})
    (outdir / 'config.json').write_text(json.dumps(cfg))

    mods = '\n'.join(f'module load {m}' for m in a.module_load.split(';') if m.strip())
    sb = ['#!/bin/bash',
          '#SBATCH -J vmc_sweep',
          f'#SBATCH --array=0-{a.nodes - 1}' + (f'%{a.max_concurrent}' if a.max_concurrent else ''),
          '#SBATCH --nodes=1', '#SBATCH --ntasks=1',
          f'#SBATCH --cpus-per-task={a.cores_per_node}',
          f'#SBATCH --time={a.time}',
          f'#SBATCH --output={outdir}/logs/sweep_%A_%a.log',
          '#SBATCH --open-mode=append']
    if a.partition: sb.append(f'#SBATCH --partition={a.partition}')
    if a.account:   sb.append(f'#SBATCH --account={a.account}')
    if a.mem:       sb.append(f'#SBATCH --mem={a.mem}')
    sb += ['', 'set -u', mods,
           '# one thread per VMC worker: avoid BLAS/OpenMP oversubscription',
           'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1',
           'echo "$(date) host=$(hostname) job=$SLURM_JOB_ID task=$SLURM_ARRAY_TASK_ID"',
           '# compile on the node into node-local scratch',
           'BINDIR=${TMPDIR:-/tmp}/vmc_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}',
           'mkdir -p "$BINDIR"',
           f'gfortran {a.fflags} -o "$BINDIR/heg_pf_vmc" "{src}" {a.lapack} || '
           '{ echo "COMPILATION FAILED"; exit 1; }',
           'export VMC_EXE="$BINDIR/heg_pf_vmc"',
           f'python3 -u "{me}" worker --outdir "{outdir}"',
           'rm -rf "$BINDIR"', '']
    (outdir / 'run_array.sbatch').write_text('\n'.join(sb))
    if a.no_submit:
        print(f'# scripts written to {outdir} (not submitted)')
        return
    jid = subprocess.check_output(['sbatch', '--parsable', str(outdir / 'run_array.sbatch')]
                                  ).decode().strip().split(';')[0]
    print(f'Submitted array job {jid}')
    print(f'Watch live:   tail -f {outdir}/sweep.log')
    print(f'Queue:        squeue -u $USER      Cancel: scancel {jid}')
    print('Resume later: rerun this same command AFTER the array job has ended')
    print('              (do not resubmit while it is still running: config.json defines ownership)')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode', nargs='?', default='submit', choices=['submit', 'worker'])
    ap.add_argument('--outdir', default='results/sweep')
    ap.add_argument('--src', default='./heg_pf_vmc_accuracy_v5.f90')
    ap.add_argument('--analyzer', default='./analyze_parallel.py')
    ap.add_argument('--nseeds', type=int, default=3)
    ap.add_argument('--kappa-ph', type=float, default=1.0)
    ap.add_argument('--vext-alpha', type=float, default=VEXT_ALPHA_DEFAULT)
    ap.add_argument('--vext-max', type=float, default=1.0)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--no-submit', action='store_true', help='write scripts, do not sbatch')
    ap.add_argument('--nodes', type=int, default=4, help='number of array tasks (= nodes)')
    ap.add_argument('--cores-per-node', type=int, default=96, help='ACES cpu nodes: 96')
    ap.add_argument('--time', default='24:00:00')
    ap.add_argument('--stop-margin', type=float, default=60.0,
                    help='minutes before walltime after which no new grid point is started '
                         '(must exceed the time of one worker + finalisation) [60]')
    ap.add_argument('--partition', default='cpu')
    ap.add_argument('--account', default='')
    ap.add_argument('--mem', default='488G', help='per node (ACES cpu nodes: 488G)')
    ap.add_argument('--max-concurrent', type=int, default=0)
    ap.add_argument('--module-load', default='', help='";"-separated modules')
    ap.add_argument('--fflags', default='-O2 -march=native')
    ap.add_argument('--lapack', default='-llapack -lblas',
                    help='use --lapack=-lopenblas (equals sign needed for values starting with -)')
    ap.add_argument('--N', default='16,54,128')
    ap.add_argument('--extra-n', action='append', default=[], metavar='N:NCELL:NCUT',
                    help='define an extra size, e.g. --extra-n 32:3:9 (N=2*ncell^3 keeps the '
                         'lattice constant of N=16/54/128)')
    ap.add_argument('--rs-min', type=float, default=1.0)
    ap.add_argument('--rs-max', type=float, default=10.0)
    ap.add_argument('--rs-step', type=float, default=0.5)
    ap.add_argument('--lambda-min', type=float, default=0.10)
    ap.add_argument('--lambda-max', type=float, default=1.50)
    ap.add_argument('--lambda-step', type=float, default=0.10)
    ap.add_argument('--omega-min', type=float, default=1.0 / HARTREE_EV)
    ap.add_argument('--omega-max', type=float, default=10.0 / HARTREE_EV)
    ap.add_argument('--omega-step', type=float, default=1.0 / HARTREE_EV)
    ap.add_argument('--ntwist', default='1,8,27')
    a = ap.parse_args()

    if a.mode == 'submit':
        if not 1 <= a.nseeds <= len(SEED_POOL):
            ap.error(f'--nseeds must be 1-{len(SEED_POOL)}')
        for spec in a.extra_n:
            n_, nc_, cut_ = (int(x) for x in spec.split(':'))
            N_SETTINGS[n_] = dict(ncell=nc_, ncut=cut_, nblocks=40, nsteps=200,
                                  ndecorr=6, nequil=3000)
            if cut_ < 3 * nc_:
                print(f'# WARNING: N={n_}: ncut={cut_} < 3*ncell={3 * nc_} (code recommends >= 3*ncell)')
            if n_ != 2 * nc_ ** 3:
                print(f'# NOTE: N={n_} with ncell={nc_} is {n_ / nc_ ** 3:.3f} electrons/cell, not 2; '
                      f'its lattice constant differs from N=16/54/128')
        bad = [n for n in map(int, a.N.split(',')) if n not in N_SETTINGS]
        if bad:
            ap.error(f'no N_SETTINGS entry for N={bad}; use --extra-n N:NCELL:NCUT')
        mode_submit(a)
        return
    cfg = json.loads((Path(a.outdir).resolve() / 'config.json').read_text())
    for k, v in cfg.get('n_settings', {}).items():
        N_SETTINGS[int(k)] = v
    mode_worker(cfg)


if __name__ == '__main__':
    main()
