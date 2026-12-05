process minimize_energy {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_medium'
    label 'process_gpu'

    input:
        tuple val(name), path('input/*')
        path md_config

    output:
        tuple val(name), path("system_setup/*")

    script:
        """
        mkdir -p system_setup

        python3 ${moduleDir}/resources/minimize_energy.py --system_dir input --output_dir system_setup --mdconfig ${md_config} 
        """
}