include { production } from '../../modules/production/production/main.nf'

workflow RUN_PRODUCTION {
    take:
        equilibrated_systems // Channel of [meta, size, system files]

    main:
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        production(
            equilibrated_systems,
            md_config
        )

    emit:
        production.out
}