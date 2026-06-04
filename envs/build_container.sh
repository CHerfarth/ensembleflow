#!/bin/bash
#SBATCH --time=4:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --job-name=build_sif

mkdir -p /var/tmp/$USER/singularity
export SINGULARITY_TMPDIR=/var/tmp/$USER/singularity
export SINGULARITY_CACHEDIR=/var/tmp/$USER/singularity
singularity build --fakeroot env.sif Singularity.def
