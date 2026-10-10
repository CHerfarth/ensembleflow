process clean {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path md_config

    output:
        tuple val(name), path("cleaned/*")

    script:
        """
        mkdir -p cleaned
        cp -L input/* cleaned/

        echo "============= Running pdb4amber ==================" >> cleaned/log.log
        pdb4amber -i cleaned/04c_post_propka.pdb -o cleaned/05_pdb4amber.pdb --nohyd >> cleaned/log.log 2>&1
        """
}
