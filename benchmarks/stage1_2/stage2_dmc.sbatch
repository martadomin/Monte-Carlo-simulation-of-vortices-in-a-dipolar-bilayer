#!/bin/bash
#SBATCH --job-name=S2_DMC
#SBATCH --account=lab_upc59
#SBATCH --partition=high-cpu
#SBATCH --qos=lab_upc59
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.log
#
# Array job: one line of the parameter file per array index.
# Submit from benchmarks/stage1_2:   sbatch --array=1-K[%M] stage2_dmc.sbatch params/<file>.txt
# (--cpus-per-task / --time on the command line override the defaults above)
./run_task.sh stage2_dmc.jl "$1"
