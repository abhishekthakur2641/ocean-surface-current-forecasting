#!/bin/bash
#SBATCH --job-name=results
#SBATCH --partition=lo-core
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=logs/results_%j.out
#SBATCH --error=logs/results_%j.err

set -e
cd "$SLURM_SUBMIT_DIR"
module purge
module load r/4.6.1

export DUCKDB_MEMORY_LIMIT=16GB
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript all_results.R