include { equilibrate_systems } from '../../modules/equilibration/equilibrate_systems/main.nf'

workflow EQUILIBRATE {
    take:
        minimized_systems // Channel of [meta, size, system files]

    main:
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        equilibrate_systems(
            minimized_systems,
            md_config
        )

    emit:
        equilibrate_systems.out
}