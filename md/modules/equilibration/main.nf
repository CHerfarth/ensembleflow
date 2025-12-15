process equilibrate_systems {
    conda params.conda_env
    label 'process_long'
    label 'process_gpu'
    input:
        path input_dirs 
    output: 
        path "complexes/*" 
    script:
        """
        mkdir -p complexes
        python3 ${moduleDir}/resources/equilibrate.py --input_dir .  --output_dir complexes
        """
}


