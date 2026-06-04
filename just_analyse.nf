if (!params.input_dir) { error "Missing required parameter: --input_dir" }

include { SYSTEM_SETUP } from './modules/system_setup/main.nf'
include {equilibrate_systems} from './modules/equilibration/main.nf'
include {production} from './modules/production/main.nf'
include {ANALYSE} from './modules/analysis/main.nf'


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