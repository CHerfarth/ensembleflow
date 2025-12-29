#!/bin/bash
#SBATCH -n 1
#SBATCH --time=248:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=1
#SBATCH --mail-user=herfarcf@kaust.edu.sa
#SBATCH --mail-type=ALL

module load java

nextflow run md/main.nf  --input_csv data/overath_preprocessed.csv \
	-profile conda \
	-c md/conf/kaust.config \
	-resume
