#!/bin/bash
#SBATCH -n 1
#SBATCH --time=248:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=1
#SBATCH --mail-user=herfarcf@kaust.edu.sa
#SBATCH --mail-type=ALL

module load java

nextflow run md/just_analyse.nf  --input_dir results/complexes \
	-profile conda \
	-c md/conf/kaust.config \
	-output-dir analysis
