

process production {
    conda params.conda_env
    input:
        path input_dirs 
    output: 
        path "produced/*" 
    publishDir "${params.output}", mode: 'copy'
    script:
        """
        mkdir -p produced
        python3 ${moduleDir}/resources/production.py --input_dir .  --output_dir produced
        """
}