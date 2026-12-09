#!/bin/bash
#SBATCH --job-name=S1_VMC
#SBATCH --account=lab_upc59
#SBATCH --partition=high-cpu
#SBATCH --qos=lab_upc59
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%A_%a.log
#
# Array job: one line of the parameter file per array index.
# Submit from benchmarks/stage1_2:   sbatch --array=1-K[%M] stage1_vmc.sbatch params/<file>.txt
# (--cpus-per-task / --time on the command line override the defaults above)
./run_task.sh stage1_vmc.jl "$1"
