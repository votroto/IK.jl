#!/bin/bash
#SBATCH --time=23:59:00
#SBATCH --partition=amd
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G

module load Gurobi
module load Julia/1.10.0-linux-x86_64

julia --project ./experiments/run_stats.jl feasible icub_v2_10 feas 200
