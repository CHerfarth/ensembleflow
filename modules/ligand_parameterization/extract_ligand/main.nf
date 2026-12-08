process extract_ligand {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_low'

    input:
        tuple val(name), path('input/*')
        path md_config

    output:
        tuple val(name), path("ligand_extracted/*")

    script:
        """
        mkdir -p ligand_extracted
        python3 ${moduleDir}/resources/extract_ligand.py --system_dir input --output_dir ligand_extracted --mdconfig ${md_config}
        """
}