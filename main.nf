include { SYSTEM_SETUP } from './modules/system_setup/main.nf'
//include { EQUILIBRATE } from './modules/equilibration/main.nf'
//include { RUN_PRODUCTION } from './modules/production/main.nf'
//include { ANALYSE } from './modules/analysis/main.nf'


workflow {
    main:
        if (!params.input_csv) { error "Missing required parameter: --input_csv" }
        if (!params.input_dir) { error "Missing required parameter: --input_dir" }
        if (workflow.containerEngine == 'singularity' && !params.singularity_container) {
            error "Missing required parameter: --singularity_container when using the Singularity profile"
        }

        system_setup = SYSTEM_SETUP()
        //equilibrated = EQUILIBRATE(system_setup)
        //produced = RUN_PRODUCTION(equilibrated)
        //analyzed = ANALYSE(produced)

    publish:
        minimized = system_setup
        //equilibrated = equilibrated
        //produced = produced
        //analyzed = analyzed
}

output {
    minimized {
    }
    /*equilibrated {
    }
    produced {
    }
    analyzed {
    }*/
}