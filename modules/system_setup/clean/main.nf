process clean {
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
        tuple val(name), path("cleaned/*")

    script:
        """
        mkdir -p stripped cleaned
        cp -L input/* cleaned/

        python3 ${moduleDir}/resources/strip_ligand.py --system_dir input --output_dir stripped --mdconfig ${md_config}
        python3 ${moduleDir}/resources/add_ter.py --system_dir stripped --output_dir cleaned --mdconfig ${md_config}

        echo "============= Running pdb4amber ==================" >> cleaned/log.log
        pdb4amber -i cleaned/04e_with_ter.pdb -o cleaned/05_pdb4amber.pdb --nohyd >> cleaned/log.log 2>&1
        """
}
