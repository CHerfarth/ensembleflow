MDFlow is a pipeline runs automated MD simulations in a parallel fashion for protein complexes. It is built in a modular fashion, to easily enable users to adjust the simulation steps, and adapt the pipeline to their goals.

The pipeline curently consists of 4 modules: System Setup, Equilibration, Production and Analysis. A protein complex running through this pipeline will run through these modules in this order. After each module, results and any log output are written out to an output directory. This README will explain the 4 modules in more detail:

System Setup: Takes a single input csv, containing any columns you want. The only mandatory column is a column titled pdb_path (with the paths to the pdbs of the complexes). If you want to run the full pipeline with analysis steps, the csv file additionally needs columns "ligand_chains" and "receptor_chains". In the system setup module, the inpiut csv is split up, to handle each compelx in parallel. The complex pdbs are loaded, solvent molecules are added, and the system is energy minimized. 

Equilibration: First performs NVT heating with force restraints on the protein atoms. Then performs NPT equilibration, while slowly releasing the force restraints.

Production: Performs an MD production run. 

Analysis: Analyses the MD production run. Currently calculates change in radius of gyration, change in TM score, change in RMSD of the interface, change in number of contacts. 


Output: For each protein complex in the input csv, a subdirectory will be generated in the output directory of the pipeline. THis subdirectory will contain: a log file, with all logs from the modules of the pipeline, the MD trajectory and a pickled dictionary, containing all the row entries of the inout csv as well as as all data generated in the analysis step.

Customisation: For basic configuration, a YAML file is provided in conf/md.yaml. You can set the solvent, temperature, equilibration steps, production time and more here. If you want to change more, you will need to adjust the modules. This can be done very easily by adjusting the respective python files in modules/{module_name}/resources/{file}.py. Note that you might need to adjust the conda environment (envs/env.yml) and rebuild the singularity container if you use any additional libraries. The pipeline can be adjusted to suit a lot of different needs this way.

Containerization: You can run the pipeline with conda or with singularity containerization. Running with conda works out of the box (although the first time you run the pipeline, it will take quite some time for all the conda libraries to be installed). 
To run locally with conda:
 nextflow run main.nf -profile conda --input_csv example/input/input.csv --indir example/input/pdbs/ --outdir example/output/

When running with singularity, you will first need to build the singularity container. A bash script for this is given in the envs folder (although you may need to adjust it a little). We are working on hosting a pre-built container on some hub. In case this works, running with singularity containerization will also work out of the box.
To run locally with singularity:
nextflow run main.nf -profile singularity --singularity_container /path/to/contaienr --input_csv example/input/input.csv --indir example/input/pdbs/ --outdir example/output/

This pipeline is made to run many simulations in parallel. Running locally only makes somewhat sense. You can fully utilize the pipeline when running it on a cluster (ideally with many GPUs).
When running on a cluster, you need to additionally add a specific configuration for this cluster. This configuration will define the task manager on your cluster, as well as you maximum resources. An example config for KAUSTs ibex cluster is included. To run on Ibex:

nextflow run main.nf -profile singularity -c conf/kaust.config --input_csv example/input/input.csv --indir example/input/pdbs/ --outdir example/output/


WIP: Citing all the libraries used in the pipeline.
