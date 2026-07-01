include { SYSTEM_SETUP } from './modules/system_setup/main.nf'
include { EQUILIBRATE } from './modules/equilibration/main.nf'
include { RUN_PRODUCTION } from './modules/production/main.nf'
// include { ANALYSE } from './modules/analysis/main.nf'
//include { COLLECT_AND_EMIT } from './modules/group_and_emit_output/main.nf'


workflow {
    main:
        if (!params.input_csv) { error "Missing required parameter: --input_csv" }
        if (!params.input_dir) { error "Missing required parameter: --input_dir" }
        if (workflow.containerEngine == 'singularity' && !params.singularity_container) {
            error "Missing required parameter: --singularity_container when using the Singularity profile"
        }

        system_setup = SYSTEM_SETUP()
        
        md_config = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/conf/md.yaml").text)
        n_trajectories = md_config["system_setup"]["trajs_per_systems"] as Integer

        replicated = system_setup.flatMap { id, sys_dir ->
            (0..<n_trajectories).collect { traj_index ->
                def meta = [id: "${id}_traj_${traj_index}", traj_index: traj_index]
                tuple(meta, sys_dir)
            }
        }

        equilibrated = EQUILIBRATE(replicated)
        produced = RUN_PRODUCTION(equilibrated)
        //analyzed = ANALYSE(produced)
        //done = COLLECT_AND_EMIT(analyzed)
        //done = COLLECT_AND_EMIT(produced)

//     publish:
//         done = done 
// }

// output {
//     done {
//     }
}