

process equilibrate_systems {
    conda params.conda_env
    input:
        path input_dirs 
    output: 
        path "equilibrated/*" 
    script:
        """
        mkdir -p equilibrated
        python3 ${moduleDir}/resources/equilibrate.py --input_dir .  --output_dir equilibrated
        """
}


