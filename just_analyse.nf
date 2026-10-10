if (!params.input_dir) { error "Missing required parameter: --input_dir" }

include { EQUILIBRATE } from './subworkflows/equilibration/main.nf'
include { RUN_PRODUCTION } from './subworkflows/production/main.nf'
include { ANALYSE } from './subworkflows/analysis/main.nf'


workflow {
    // Create a channel from subdirectories
    subdirs = Channel.fromPath("${params.input_dir}/*", type: 'dir')
    
    results = ANALYSE(subdirs) //DEBUG-> WAS ANALYSIS() CHANGED TO ANALYSE TO MATCH MODULE NAME
    
    publish:
        analyzed = results
        }

output {
    analyzed {
    }
}