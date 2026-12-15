#!/usr/bin/env python3
"""Run independent 3D TABC twists x seeds as separate processes.

Every worker gets its OWN RNG seed, derived from (base seed, twist index).
With a shared seed, the 27 twist workers of one base seed follow almost the
same random walk (the twist changes the orbitals only smoothly), so their
E_c values are ~90% correlated and the ensemble contains only as many
independent samples as there are base seeds.  --common-seeds restores the
old behaviour for a deliberate sharp twist-convergence test.
"""
import argparse, concurrent.futures, math, os, re, subprocess, sys
from pathlib import Path


def available_cpus():
    """CPUs this process may actually use.

    os.cpu_count() reports every CPU on the machine even when the shell is
    pinned to a subset (taskset, numactl, a cgroup/cpuset, some batch
    systems).  Launching one worker per *installed* CPU while the affinity
    mask allows only one means N processes time-slicing a single core: the
    run looks parallel in `ps` but takes N times as long."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:            # not Linux
        return os.cpu_count() or 1

# keys the launcher owns; any copy in the template is removed first
WORKER_KEYS = ('ntwist', 'twist_mode', 'theta', 'seed')


def mp_twist(index, nside):
    idx = index
    i1 = idx % nside
    i2 = (idx // nside) % nside
    i3 = idx // (nside * nside)
    return tuple((i + 0.5) / nside - 0.5 for i in (i1, i2, i3))


def worker_seed(base_seed, twist_index, common):
    """Distinct seed per (base seed, twist).  rng_seed() in the Fortran code
    scrambles the integer with a 64-bit multiplier, so adjacent integers give
    unrelated streams; the *1000 keeps seeds unique for ntwist <= 999 and
    makes the base seed recoverable by eye."""
    if common:
        return base_seed
    return base_seed * 1000 + twist_index


def strip_keys(text, keys):
    """Remove `key = value,` assignments (theta may carry three values)."""
    for key in keys:
        pat = re.compile(r'^\s*' + re.escape(key) + r'\s*=\s*[^\n/]*?,?\s*$\n?', re.I | re.M)
        text = pat.sub('', text)
        # inline occurrences on a shared line: "a=1, seed=101, b=2"
        pat2 = re.compile(r'\b' + re.escape(key) + r'\s*=\s*(?:[-+0-9.eEdD]+\s*,\s*){0,2}[-+0-9.eEdD]+\s*,?', re.I)
        text = pat2.sub('', text)
    return text


def make_input(template, out, theta, seed):
    text = template.rstrip()
    if text.endswith('/'):
        text = text[:-1].rstrip()
    text = strip_keys(text, WORKER_KEYS).rstrip()
    overrides = (
        "\n ntwist=1,\n"
        " twist_mode=1,\n"
        " theta=%.17g, %.17g, %.17g,\n" % theta +
        " seed=%d,\n" % seed
    )
    Path(out).write_text(text + overrides + "/\n")


FLOAT = r'([+-]?[0-9.]+(?:[Ee][+-]?[0-9]+)?)'


def parse_log(path):
    text = Path(path).read_text(errors='replace')
    m_ec = re.search(r'^#\s*E_c,el-ph /N\s*=\s*' + FLOAT + r'\s*\+/-\s*' + FLOAT, text, re.M)
    if not m_ec:
        return {'ok': False, 'error': 'No E_c,el-ph /N line found'}
    m_acc = re.search(r'^#\s*accept\s*=\s*' + FLOAT, text, re.M)
    m_tau = re.search(r'\(tau\s*=\s*' + FLOAT, text)
    m_ess = re.search(r'ESS / N\s*=\s*' + FLOAT, text)
    m_pt = re.search(r'E_c,el-ph /N \(PT\)\s*=\s*' + FLOAT, text)
    m_kopt = re.search(r'^#KOPT\s+' + r'\s+'.join([FLOAT] * 5), text, re.M)
    out = {
        'ok': True,
        'ec': float(m_ec.group(1)),
        'ec_se': float(m_ec.group(2)),
        'accept': float(m_acc.group(1)) if m_acc else math.nan,
        'tau': float(m_tau.group(1)) if m_tau else math.nan,
        'ess_ratio': float(m_ess.group(1)) if m_ess else math.nan,
        'ec_pt': float(m_pt.group(1)) if m_pt else math.nan,
        'kappa_opt': math.nan, 'kappa_opt_se': math.nan,
        'ec_opt': math.nan, 'ec_opt_se': math.nan,
    }
    if m_kopt:
        out.update(kappa_opt=float(m_kopt.group(1)), kappa_opt_se=float(m_kopt.group(2)),
                   ec_opt=float(m_kopt.group(3)), ec_opt_se=float(m_kopt.group(4)))
    out['kscan'] = [tuple(float(x) for x in m.groups())
                    for m in re.finditer(r'^#KSCAN\s+' + r'\s+'.join([FLOAT] * 4), text, re.M)]
    return out


def run_one(job):
    idx, twist, base_seed, seed, template, exe, root, resume = job
    jobdir = root / f'twist_{idx:04d}' / f'seed_{base_seed}'
    jobdir.mkdir(parents=True, exist_ok=True)
    infile = jobdir / 'input.in'
    outfile = jobdir / 'run.out'
    if resume and outfile.exists():
        parsed = parse_log(outfile)
        if parsed['ok']:
            return idx, twist, base_seed, seed, 'SKIP', parsed
    make_input(template, infile, twist, seed)
    try:
        with outfile.open('w') as fh, infile.open('r') as fin:
            p = subprocess.run([str(exe)], stdin=fin, stdout=fh, stderr=subprocess.STDOUT)
        parsed = parse_log(outfile)
        if p.returncode != 0:
            return idx, twist, base_seed, seed, 'FAIL', {'ok': False, 'error': f'exit {p.returncode}'}
        return idx, twist, base_seed, seed, 'DONE', parsed
    except Exception as exc:
        return idx, twist, base_seed, seed, 'FAIL', {'ok': False, 'error': str(exc)}


def main():
    ap = argparse.ArgumentParser(description='Run independent 3D TABC twists and seeds in parallel.')
    ap.add_argument('--input', required=True)
    ap.add_argument('--exe', default='./heg_pf_vmc_accuracy_v5')
    ap.add_argument('--ntwist', type=int, required=True, help='Must be a perfect cube for deterministic MP grid.')
    ap.add_argument('--seeds', default='101,202,303', help='base seeds; each worker gets base*1000+twist')
    ap.add_argument('--jobs', type=int, default=0,
                    help='concurrent workers (default: number of CPUs this process may use)')
    ap.add_argument('--outdir', default='results/parallel_tabc')
    ap.add_argument('--no-resume', action='store_true')
    ap.add_argument('--common-seeds', action='store_true',
                    help='OLD behaviour: same RNG seed for every twist of a base seed (correlated twists)')
    ap.add_argument('--print-jobs', action='store_true',
                    help='write the worker inputs, print one shell command per worker and exit; '
                         'feed to any scheduler, e.g.  --print-jobs | xargs -P 16 -I{} sh -c "{}"')
    ap.add_argument('--shard', default=None, metavar='I/M',
                    help='run only jobs with index %% M == I (for SLURM job arrays sharing one --outdir); '
                         'run once more without --shard afterwards to collect the CSVs (resume skips finished workers)')
    args = ap.parse_args()
    shard_i, shard_m = 0, 1
    if args.shard:
        shard_i, shard_m = (int(x) for x in args.shard.split('/'))
        if not (0 <= shard_i < shard_m):
            raise SystemExit('--shard must be I/M with 0 <= I < M')
    nside = round(args.ntwist ** (1 / 3))
    if nside ** 3 != args.ntwist:
        raise SystemExit('ntwist must be nside^3 for deterministic Monkhorst-Pack TABC')
    if not args.common_seeds and args.ntwist > 999:
        raise SystemExit('per-worker seed scheme base*1000+twist needs ntwist <= 999')
    exe = Path(args.exe).resolve()
    if not exe.exists():
        raise SystemExit(f'executable not found: {exe}')
    template = Path(args.input).resolve().read_text()
    root = Path(args.outdir).resolve()
    root.mkdir(parents=True, exist_ok=True)
    seeds = [int(x) for x in args.seeds.split(',') if x.strip()]
    jobs = []
    k = 0
    for i in range(args.ntwist):
        th = mp_twist(i, nside)
        for base in seeds:
            if k % shard_m == shard_i:
                jobs.append((i + 1, th, base, worker_seed(base, i + 1, args.common_seeds),
                             template, exe, root, not args.no_resume))
            k += 1
    ncpu = available_cpus()
    if args.jobs <= 0:
        args.jobs = max(1, ncpu)
    print(f'# CPUs on this machine: {os.cpu_count()};  usable by this process (affinity mask): {ncpu}')
    if ncpu == 1 and args.jobs > 1:
        print('# WARNING: this process is restricted to ONE CPU, so the workers will share it')
        print('#          and the run will NOT be faster than running them one at a time.')
        print('#          Check with:  taskset -pc $$     (and: nproc --all, cat /proc/self/status | grep Cpus_allowed_list)')
        print('#          Fix with:    taskset -c 0-$((NCORES-1)) python3 scripts/run_tabc_parallel.py ...')
    elif args.jobs > ncpu:
        print(f'# NOTE: --jobs {args.jobs} exceeds the {ncpu} usable CPUs; workers will share cores.')
    print(f'# Launching {len(jobs)} independent jobs with max_workers={args.jobs}'
          + (f' (shard {shard_i}/{shard_m} of {k})' if shard_m > 1 else ''))
    print(f'# {args.ntwist} twists x {len(seeds)} base seeds; worker seeds '
          + ('SHARED across twists (--common-seeds)' if args.common_seeds else 'unique per (twist, seed)'))
    if args.print_jobs:
        for idx, th, base, seed, template_, exe_, root_, _ in jobs:
            jobdir = root_ / f'twist_{idx:04d}' / f'seed_{base}'
            jobdir.mkdir(parents=True, exist_ok=True)
            make_input(template_, jobdir / 'input.in', th, seed)
            print(f'{exe_} < {jobdir / "input.in"} > {jobdir / "run.out"} 2>&1')
        print(f'# {len(jobs)} commands; run them, then rerun this script without --print-jobs '
              f'to collect (resume skips finished workers)', file=sys.stderr)
        return
    rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(run_one, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            idx, th, base, seed, status, parsed = fut.result()
            rows.append((idx, th, base, seed, status, parsed))
            if parsed.get('ok'):
                extra = ''
                if not math.isnan(parsed['ec_opt']):
                    extra = f' k*={parsed["kappa_opt"]:.3f} Ec*(k*)={parsed["ec_opt"]:+.6e}'
                print(f'twist={idx:4d} seed={base:6d}/{seed:9d} {status:4s} '
                      f'theta=({th[0]:+.5f},{th[1]:+.5f},{th[2]:+.5f}) '
                      f'Ec/N={parsed["ec"]:+.8e} SE={parsed["ec_se"]:.3e} acc={parsed["accept"]:.3f}{extra}', flush=True)
            else:
                print(f'twist={idx:4d} seed={base:6d}/{seed:9d} {status:4s} ERROR={parsed.get("error")}', flush=True)
    csv = root / ('raw_results.csv' if shard_m == 1 else f'raw_results_shard{shard_i}of{shard_m}.csv')
    with csv.open('w') as f:
        f.write('twist,theta_x,theta_y,theta_z,seed,worker_seed,status,ec_per_electron,ec_se,'
                'acceptance,tau,ess_ratio,ec_pt,kappa_opt,kappa_opt_se,ec_opt,ec_opt_se\n')
        for idx, th, base, seed, status, p in sorted(rows, key=lambda r: (r[0], r[2])):
            if p.get('ok'):
                f.write(f'{idx},{th[0]:.17g},{th[1]:.17g},{th[2]:.17g},{base},{seed},{status},'
                        f'{p["ec"]:.12e},{p["ec_se"]:.12e},{p["accept"]:.8f},{p["tau"]:.8f},{p["ess_ratio"]:.8f},'
                        f'{p["ec_pt"]:.12e},{p["kappa_opt"]:.8f},{p["kappa_opt_se"]:.8f},'
                        f'{p["ec_opt"]:.12e},{p["ec_opt_se"]:.12e}\n')
            else:
                f.write(f'{idx},{th[0]:.17g},{th[1]:.17g},{th[2]:.17g},{base},{seed},{status},,,,,,,,,,\n')
    # kappa-scan table, one row per (twist, seed, kappa)
    ks = root / ('kappa_scan.csv' if shard_m == 1 else f'kappa_scan_shard{shard_i}of{shard_m}.csv')
    with ks.open('w') as f:
        f.write('twist,seed,kappa,ec_per_electron,ec_se,ess_ratio\n')
        for idx, th, base, seed, status, p in sorted(rows, key=lambda r: (r[0], r[2])):
            for k, ec, se, ess in p.get('kscan', []):
                f.write(f'{idx},{base},{k:.6f},{ec:.12e},{se:.12e},{ess:.8f}\n')
    print(f'# Raw results: {csv}')
    print(f'# kappa scan : {ks}')


if __name__ == '__main__':
    try:
        main()
    except BrokenPipeError:      # e.g. --print-jobs piped into head
        os._exit(0)
