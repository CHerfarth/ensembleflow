#!/bin/bash
#SBATCH --job-name=nf-orchestrator
#SBATCH --time=1-00:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --output=nf-orchestrator_%j.log
#SBATCH --partition=batch
#SBATCH --account=pi-aroldst

cd /ibex/user/civekfk/mdflow2
module load singularity

nextflow run main.nf -profile singularity -c conf/kaust.config \
  --singularity_container /ibex/user/civekfk/mdflow2/envs/env.sif \
  --input_csv example/input/input.csv \
  --input_dir example/input/pdbs/ \
  
  -resume scruffy_lumiere
