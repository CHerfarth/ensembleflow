include { structure_files } from '../../modules/analysis/structure_files/main.nf'
include { analysis } from '../../modules/analysis/analysis/main.nf'

workflow ANALYSE {
    take:
        produced // Channel of [meta, size, production files] per trajectory

    main:
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        structured = structure_files(
            produced.map { meta, size, files -> tuple(meta.name, meta.id, files) }
        )
        per_system = structured.groupBy()
        analysis(
            per_system,
            md_config
        )

    emit:
        analysis.out
}