process analysis{
    conda params.conda_env
    label 'process_low'

    input:
        path input_dirs

    output:
        path "complexes/*"

    script:
        """
        mkdir -p complexes
        python3 ${moduleDir}/resources/analyze_dcd.py --input_dir . --output_dir complexes
        """
}
