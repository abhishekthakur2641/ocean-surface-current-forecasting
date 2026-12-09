#!/bin/bash
#SBATCH --job-name=combine_mv_arx_n
#SBATCH --partition=lo-core
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=logs/combine_mv_arx_n_%j.out
#SBATCH --error=logs/combine_mv_arx_n_%j.err

module purge
module load r/4.6.1

export DUCKDB_MEMORY_LIMIT=16GB
# Optional: set DUCKDB_TEMP_ROOT to an approved writable scratch directory.
# Otherwise R uses its session temporary directory.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript combine_method4_parts.R
