#!/bin/bash
#SBATCH --time=23:59:00
#SBATCH --ntasks=18
#SBATCH --partition=amd
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G

module load Gurobi
module load Julia/1.10.0-linux-x86_64

srun -l --multi-prog ./experiments/slurm_stats.conf
