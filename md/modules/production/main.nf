

process production {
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
        python3 ${moduleDir}/resources/production.py --input_dir .  --output_dir complexes
        """
}