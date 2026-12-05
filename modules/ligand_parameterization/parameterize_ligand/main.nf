process parameterize_ligand {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_low'

    input:
        tuple val(name), path('input/*')
        path md_config
        path ligand_templates_dir

    output:
        tuple val(name), path("ligand_parameterized/*")

    script:
        """
        mkdir -p ligand_parameterized
        python3 ${moduleDir}/resources/parameterize_ligand.py --system_dir input --output_dir ligand_parameterized --mdconfig ${md_config} --ligand_templates_dir ${ligand_templates_dir}
        """
}