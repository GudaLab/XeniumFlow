#!/usr/bin/env bash
#SBATCH --job-name=XeniumFlow-test
#SBATCH --partition=bsbc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=XeniumFlow-test-%j.out
#SBATCH --error=XeniumFlow-test-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from XeniumFlow}"
export XS_DAVIS_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
exec Rscript scripts/run_tests.R "$@"
