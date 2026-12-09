#!/bin/bash
#SBATCH --job-name=coef_dependence
#SBATCH --partition=lo-core
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=logs/coef_dependence_%j.out
#SBATCH --error=logs/coef_dependence_%j.err

set -e
cd "$SLURM_SUBMIT_DIR"

module purge
module load r/4.6.1

export DUCKDB_MEMORY_LIMIT=8GB
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export COEF_BATCH_SIZE=${COEF_BATCH_SIZE:-100}
export COEF_TEST_LOCATIONS=${COEF_TEST_LOCATIONS:-0}
export PLOT_ONLY=${PLOT_ONLY:-TRUE}

Rscript coefficient_dependence_results.R
