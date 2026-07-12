include { SYSTEM_SETUP } from './modules/system_setup/main.nf'
include { EQUILIBRATE } from './modules/equilibration/main.nf'
include { RUN_PRODUCTION } from './modules/production/main.nf'
include { ANALYSE } from './modules/analysis/main.nf'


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
                def meta = [id: "${id}_traj_${traj_index}", name: id, traj_index: traj_index]
                tuple(meta, n_trajectories, sys_dir)
            }
        }

        //equilibrated = EQUILIBRATE(replicated)
        //produced = RUN_PRODUCTION(equilibrated)
        //analyzed = ANALYSE(produced)

     publish:
        replicated = replicated 
        /*equilibrated = equilibrated
        produced = produced
        analyzed = analyzed*/
 }

output {
    replicated {
        mode params.publish_dir_mode
        path { meta, size, files ->
            files >> "${meta.name}/traj_${meta.traj_index}/" }
    }
    /*equilibrated {
        mode params.publish_dir_mode
        path { meta, size, files ->
            files >> "${meta.name}/traj_${meta.traj_index}/" }
    }
    produced {
        mode params.publish_dir_mode
        path { meta, size, files ->
            files >> "${meta.name}/traj_${meta.traj_index}/" }
    }
    analyzed {
        mode params.publish_dir_mode
        path { name, files -> files >> "${name}/" }
    }*/
}