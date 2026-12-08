process prepare_glycans {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_low'

    input:
        tuple val(name), path('input/*'), path('glycans/*')
        path md_config

    output:
        tuple val(name), path("glycans_prepared/*")

    script:
        """
        mkdir -p glycans_prepared
        cp -L input/* glycans_prepared/
        python3 ${moduleDir}/resources/prepare_glycans.py --system_dir input --glycan_dir glycans --output_dir glycans_prepared --mdconfig ${md_config}
        """
}
