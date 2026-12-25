process protonate {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_medium'
    input:
        tuple val(name), path('input/*'), path('glycans/*')
        path md_config

    output:
        tuple val(name), path("protonated/*")

    script:
        """
        mkdir -p protonated
        mkdir -p merged
        mkdir -p renumbered

        # Glycans go back in before reduce, so it doesn't flip the amide of
        # an N-glycosylated Asn (no-op copy when the system has none).
        python3 ${moduleDir}/resources/merge_glycans.py --system_dir input --glycan_dir glycans --output_dir merged --mdconfig ${md_config}
        python3 ${moduleDir}/resources/renumber_residues.py --system_dir merged --output_dir renumbered --mdconfig ${md_config}
        python3 ${moduleDir}/resources/protonate.py --system_dir renumbered --output_dir protonated --mdconfig ${md_config} 
        """
}