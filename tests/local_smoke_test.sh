#!/usr/bin/env bash
# Local end-to-end check of the sweep pipeline WITHOUT Slurm (no scheduler, one machine).
# Compiles the Fortran, writes the sweep scripts for ONE tiny grid point (N=16, rs=4,
# lambda_ref=0.1, omega=1 eV, 1 twist, 2 seeds), runs the worker locally, and checks that
# a sane row lands in sweep_results.csv.   Takes a few minutes on 2+ cores.
#
# Usage (from anywhere):   bash tests/local_smoke_test.sh [LAPACK_FLAGS]
#   LAPACK_FLAGS defaults to "-lopenblas"; use e.g. "-llapack -lblas" if that is what you have.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CODE="$HERE/code"
LAPACK="${1:--lopenblas}"
OUT="${SMOKE_OUT:-$(mktemp -d)/smoke}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

echo "== 1. compile =="
mkdir -p "$OUT/bin"
gfortran -O2 -march=native -o "$OUT/bin/heg_pf_vmc" "$CODE/heg_pf_vmc_accuracy_v5.f90" $LAPACK
echo "compiled OK"

echo "== 2. write sweep config (no sbatch) =="
cd "$CODE"
python3 sweep_slurm.py --no-submit --nodes 1 --cores-per-node 2 --time 01:00:00 --stop-margin 1 \
    --N 16 --ntwist 1 --nseeds 2 \
    --rs-min 4 --rs-max 4 --lambda-min 0.1 --lambda-max 0.1 \
    --omega-min 0.0367647 --omega-max 0.0367647 \
    --src "$CODE/heg_pf_vmc_accuracy_v5.f90" --analyzer "$CODE/analyze_parallel.py" \
    --outdir "$OUT"

echo "== 3. run the worker locally =="
mkdir -p "$OUT/tmp"
VMC_EXE="$OUT/bin/heg_pf_vmc" SLURM_ARRAY_TASK_ID=0 SLURM_CPUS_PER_TASK=2 TMPDIR="$OUT/tmp" \
    python3 -u sweep_slurm.py worker --outdir "$OUT"

echo "== 4. check result =="
cat "$OUT/sweep_results.csv"
python3 -I - "$OUT/sweep_results.csv" << 'PY'
import csv, sys, math
rows = list(csv.DictReader(open(sys.argv[1])))
assert len(rows) == 1, f"expected 1 row, got {len(rows)}"
r = rows[0]
ec = float(r['ec'])
assert r['run_ok'] == '1' and math.isfinite(ec) and ec < 0, f"bad row: {r}"
print(f"SMOKE TEST PASSED   N={r['N']}  ec={ec:.4e} +/- {float(r['ec_se']):.1e}")
PY
echo "output kept in: $OUT"
