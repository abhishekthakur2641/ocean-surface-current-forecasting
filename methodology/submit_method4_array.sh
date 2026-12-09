#!/bin/bash
#SBATCH --job-name=mv_arx_n
#SBATCH --partition=lo-core
#SBATCH --array=1-2320
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/mv_arx_n_%A_%a.out
#SBATCH --error=logs/mv_arx_n_%A_%a.err

module purge
module load r/4.6.1

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript method4_mv_arx_neighbor_array.R
