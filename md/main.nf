if (!params.input_csv) { error "Missing required parameter: --input_csv" }

include { system_setup; split_input_csv } from './modules/prepare_input/main.nf'

workflow {
    // -------------- Split CSV into smaller chunks, then prepare input complexes --------------
    input_csv = file(params.input_csv)
    split_csvs = split_input_csv(input_csv).flatten().take(5)
    systems = system_setup(split_csvs)
}