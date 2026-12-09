#!/bin/bash
#SBATCH --job-name=uv_arx
#SBATCH --partition=lo-core
#SBATCH --array=1-2320
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=logs/uv_arx_%A_%a.out
#SBATCH --error=logs/uv_arx_%A_%a.err
 
module purge
module load r/4.6.1
 
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
 
Rscript method1_uv_arx_array.R