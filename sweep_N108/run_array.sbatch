#!/bin/bash
#SBATCH -J vmc_sweep
#SBATCH --array=0-19
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/user/u.lf371155/sweep_N108/logs/sweep_%A_%a.log
#SBATCH --open-mode=append
#SBATCH --partition=cpu
#SBATCH --account=155485224926
#SBATCH --mem=488G

set -u
module load GCC/15.2.0
module load Python/3.14.2
module load OpenBLAS/0.3.32
# one thread per VMC worker: avoid BLAS/OpenMP oversubscription
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$(date) host=$(hostname) job=$SLURM_JOB_ID task=$SLURM_ARRAY_TASK_ID"
# compile on the node into node-local scratch
BINDIR=${TMPDIR:-/tmp}/vmc_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$BINDIR"
gfortran -O2 -march=native -o "$BINDIR/heg_pf_vmc" "/home/u.lf371155/cavity/2prodex/heg_pf_vmc_accuracy_v5.f90" -lopenblas || { echo "COMPILATION FAILED"; exit 1; }
export VMC_EXE="$BINDIR/heg_pf_vmc"
python3 -u "/home/u.lf371155/cavity/2prodex/sweep_slurm.py" worker --outdir "/scratch/user/u.lf371155/sweep_N108"
rm -rf "$BINDIR"
