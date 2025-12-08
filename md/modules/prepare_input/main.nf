process prepare_input {
    conda params.conda_env

    input:
        path input_csv
    output:
        path *.cmplx
    script:
        """
        python prepare_input.py --input ${input_csv} --output_dir .
        """
}