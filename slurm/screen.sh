#!/bin/bash
#SBATCH --job-name=vdw_screen
#SBATCH --account=bernevig
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=00:59:00
#SBATCH --output=results/slurm-%j.out
# Screen every downloaded MAGNDATA entry and every antiparallel BiDB bilayer
# (fetch.py magndata and fetch.py bidb first, on a login node).
# Submit from the repo root: sbatch slurm/screen.sh   (sbatch slurm/screen.sh --fresh after changing checks.py)
set -euo pipefail
PY=${PY:-/scratch/gpfs/BERNEVIG/ak9089/envs/orb/bin/python}
export OMP_NUM_THREADS=1
for db in magndata bidb; do
    $PY screen.py $db --workers "$SLURM_CPUS_PER_TASK" "$@"
done
