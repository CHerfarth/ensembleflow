process clean {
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
        tuple val(name), path("cleaned/*")

    script:
        """
        mkdir -p stripped with_ter cleaned
        cp -L input/* cleaned/

        # Each step copies log.log from its --system_dir and appends to it, so
        # a step's header goes into the log of the directory it reads from.
        # (input/ holds links to the upstream work dir, so it is never written.)
        echo "============= Stripping ligand ==================" >> cleaned/log.log
        python3 ${moduleDir}/resources/strip_ligand.py --system_dir cleaned --output_dir stripped --mdconfig ${md_config}

        echo "============= Adding TER records ==================" >> stripped/log.log
        python3 ${moduleDir}/resources/add_ter.py --system_dir stripped --output_dir with_ter --mdconfig ${md_config}

        echo "============= Running prepareforleap ==================" >> with_ter/log.log
        python3 ${moduleDir}/resources/prepare_for_leap.py --system_dir with_ter --glycan_dir glycans --output_dir cleaned --mdconfig ${md_config}
        echo "------------- cpptraj prepareforleap output -------------" >> cleaned/log.log
        cat cleaned/prepareforleap.log >> cleaned/log.log
        """
}
