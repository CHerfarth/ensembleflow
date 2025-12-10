

process equilibrate_systems {
    conda params.conda_env
    input:
        tuple val(ids), path(pdbs), path(sims), path(trajs), path(chks)
    output: 
        path "equilibrated/*.{pdb,pkl,dcd,chk}" 
    script:
        """
        mkdir -p equilibrated
        python3 ${moduleDir}/resources/equilibrate.py --input_dir .  --output_dir equilibrated
        """
}


workflow EQUILIBRATION {
    take:
        system_setup
    main:
        equilibrated = equilibrate_systems(system_setup)
        // Handle the channel manipulation
        grouped = equilibrated.out
           .flatMap { file_list ->
            // 1. Group files by their ID (simpleName) *locally* inside this list
            // Result: [ A:[A.txt, A.pdb], B:[B.txt, B.pdb] ]
            def grouped_map = file_list.groupBy { it.simpleName }

            // 2. Transform into the tuples you want to emit
            return grouped_map.collect { id, files ->
                def pdb = files.find { it.name.endsWith('.pdb') }
                def sim = files.find { it.name.endsWith('.chk') }
                def traj = files.find { it.name.endsWith('.dcd') }
                def data = files.find { it.name.endsWith('.pkl') }
                
                // This tuple is emitted immediately to the next process
                return tuple(id, pdb, sim, traj, data)
            }
        }.buffer(params.calculation_batch_size, remainder: true)
        .map { batch -> batch.transpose() }

    emit:
        grouped
}