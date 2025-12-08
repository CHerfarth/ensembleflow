process prepare_input {
    conda params.conda_env
    input:
        path input_csv
    output:
        path "*.cmplx"
    script:
        """
        python3 ${moduleDir}/resources/prepare_input.py --csv_file ${input_csv} --output_dir .
        """
}