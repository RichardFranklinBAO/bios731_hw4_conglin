#!/bin/bash
#SBATCH --job-name=bios731_hw4
#SBATCH --array=1-6
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=logs/sim_%a.out
#SBATCH --error=logs/sim_%a.err

module load R/4.3.0

cd $SLURM_SUBMIT_DIR

mkdir -p logs results

Rscript scripts/run_sim.R
