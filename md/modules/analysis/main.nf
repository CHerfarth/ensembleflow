process analyze_dcd {
    conda params.conda_env
    label 'process_low'

    input:
        path input_dirs

    output:
        path "analysis/*"

    script:
        """
        mkdir -p analysis
        python3 ${moduleDir}/resources/analyze_dcd.py --input_dir . --output_dir analysis
        """
}
