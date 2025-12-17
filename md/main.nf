if (!params.input_csv) { error "Missing required parameter: --input_csv" }

include { SYSTEM_SETUP } from './modules/system_setup/main.nf'
include {equilibrate_systems} from './modules/equilibration/main.nf'
include {production} from './modules/production/main.nf'
include {analysis} from './modules/analysis/main.nf'



workflow {
    // -------------- Split CSV into smaller chunks, then prepare input complexes --------------
    system_setup = SYSTEM_SETUP()
    equilibrated = equilibrate_systems(system_setup)
    produced = production(equilibrated)
    analyzed = analysis(produced)

    // -------------- Publish final outputs --------------
    publish:
        minimized = system_setup.minimized
        equilibrated = equilibrated
        produced = produced
        analyzed = analyzed
}

output {
    minimized {
    }
    equilibrated {
    }
    produced {
    }
    analyzed {
    }
}