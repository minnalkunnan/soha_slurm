#!/bin/bash
#SBATCH --job-name=soha_matlab
#SBATCH --account=morsut_1757
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
cd "${PROJECT_DIR}"

mkdir -p logs Turing

module purge
module load matlab/2024a

echo "Job started at $(date)"
echo "Running in ${PROJECT_DIR}"
echo "Node list: ${SLURM_JOB_NODELIST:-unknown}"

SECONDS=0
matlab -batch "run_main"
runtime=${SECONDS}

echo "Job finished at $(date)"
printf 'Elapsed time: %02d:%02d:%02d\n' $((runtime/3600)) $(((runtime%3600)/60)) $((runtime%60))
