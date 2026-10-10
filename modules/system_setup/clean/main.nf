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
        mkdir -p temp

        python3 ${moduleDir}/resources/renumber_residues.py --system_dir input --output_dir cleaned --mdconfig ${md_config}

        echo "============= Running pdb4amber ==================" >> cleaned/log.log
        pdb4amber -i cleaned/04b_renumbered.pdb -o temp/temp.pdb --dry --nohyd -- >> cleaned/log.log 2>&1
        pdb4amber -i temp/temp.pdb -o cleaned/05_reduced.pdb --reduce -- >> cleaned/log.log 2>&1

        echo "============= Fixing LYN/CYM/HIP titratable hydrogens ==================" >> cleaned/log.log
        python3 ${moduleDir}/resources/fix_titratable_hydrogens.py --system_dir cleaned >> cleaned/log.log 2>&1
        """
}
