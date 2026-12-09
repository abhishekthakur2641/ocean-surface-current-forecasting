#!/bin/bash
#SBATCH --job-name=combine_uv_arx
#SBATCH --partition=lo-core
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=04:00:00
#SBATCH --output=logs/combine_uv_arx_%j.out
#SBATCH --error=logs/combine_uv_arx_%j.err

module purge
module load r/4.6.1

Rscript combine_method1_parts.R