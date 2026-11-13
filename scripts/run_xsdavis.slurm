#!/usr/bin/env bash
#SBATCH --job-name=XeniumFlow
#SBATCH --partition=bsbc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=XeniumFlow-%j.out
#SBATCH --error=XeniumFlow-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from XeniumFlow}"
export XS_DAVIS_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OMP_NUM_THREADS="$XS_DAVIS_THREADS" OPENBLAS_NUM_THREADS="$XS_DAVIS_THREADS"
export XS_DAVIS_HOST=127.0.0.1
export XS_DAVIS_PORT="${XS_DAVIS_PORT:-3838}"
node=$(hostname -f)
echo "XeniumFlow on $node, port $XS_DAVIS_PORT"
echo "From your computer: ssh -N -L 8787:127.0.0.1:$XS_DAVIS_PORT ${USER}@$node"
echo "Then open http://127.0.0.1:8787"
exec Rscript run_app.R
