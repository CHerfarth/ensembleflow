process extract_glycans {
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
        tuple val(name), path("glycans_extracted/*")

    script:
        """
        mkdir -p glycans_extracted
        python3 ${moduleDir}/resources/extract_glycans.py --system_dir input --output_dir glycans_extracted --mdconfig ${md_config}
        """
}
