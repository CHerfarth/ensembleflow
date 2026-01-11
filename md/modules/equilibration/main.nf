process equilibrate_systems {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    
    label 'process_long'
    label 'process_gpu'
    
    input:
        path input_dirs 
        path py_script    

    output: 
        path "complexes/*" 

    script:
        """
        mkdir -p complexes
        # CHANGED: Run the staged script file directly
        python3 ${py_script} --input_dir . --output_dir complexes
        """
}

workflow EQUILIBRATE {
    take:
        minimized_complexes // Channel of directories
    

    main:
        // Define the script location
        equilibrate_script = file("${moduleDir}/resources/equilibrate.py")

        // Pass the script as the second argument
        equilibrate_systems(minimized_complexes, equilibrate_script)

    emit:
        equilibrate_systems.out
}