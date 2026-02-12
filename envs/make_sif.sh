#!/bin/bash

#SBATCH -n 1
#SBATCH -t 10:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=1

module purge
module load singularity 

export XDG_RUNTIME_DIR=/ibex/user/civekfk/temp 
singularity build --fakeroot env.sif Singularity.def
