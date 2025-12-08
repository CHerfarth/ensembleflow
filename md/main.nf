if (!params.input_csv) { error "Missing required parameter: --input_csv" }

include { prepare_input } from './modules/prepare_input/main.nf'

workflow {
    input_csv = file(params.input_csv, check: true)
    prepare_input(input_csv)
}