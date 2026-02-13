#!/bin/bash
#SBATCH -n 1
#SBATCH -t 10:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=1

module purge
module load singularity

export XDG_RUNTIME_DIR=/ibex/user/civekfk/temp

# Absolute paths ensure SLURM finds the files
singularity build --fakeroot /ibex/user/civekfk/mdflow/env.sif \
                  /ibex/user/civekfk/mdflow/envs/Singularity.def
