#!/bin/bash
#SBATCH --job-name=gm_imp
#SBATCH --partition=lo-core
#SBATCH --array=1-2320
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=logs/gm_imp_%A_%a.out
#SBATCH --error=logs/gm_imp_%A_%a.err

module purge
module load r/4.6.1
module load matlab/R2025b

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript method0_gm_with_impute_array.R