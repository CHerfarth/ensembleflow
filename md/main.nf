if (!params.input_csv) { error "Missing required parameter: --input_csv" }

include { prepare_input } from './modules/prepare_input/main.nf'

workflow {

    prepare_input(params.input_csv)

}