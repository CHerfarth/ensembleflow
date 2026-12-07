process solvate {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_medium'
    input:
        tuple val(name), path('input/*'), path('ligand/*')
        path md_config
        path ligand_templates_dir

    output:
        tuple val(name), path("solvated/*")

    script:
        """
        mkdir -p solvated
        mkdir -p temp

        cp -L ${moduleDir}/resources/tleap_1_template.in tleap_1.in
        cp -L ${moduleDir}/resources/tleap_2_template.in tleap_2.in

        python3 ${moduleDir}/resources/prepare_tleap.py --system_dir input --ligand_dir ligand --output_dir temp --stage 1 --tleap_file tleap_1.in --mdconfig ${md_config} --ligand_templates_dir "${ligand_templates_dir}"
        echo "============= Running tleap (stage 1) ==================" >> temp/log.log
        tleap -f tleap_1.in >> temp/log.log 2>&1

        python3 ${moduleDir}/resources/prepare_tleap.py --system_dir temp --ligand_dir ligand --output_dir solvated --stage 2 --tleap_file tleap_2.in --mdconfig ${md_config} --ligand_templates_dir "${ligand_templates_dir}"
        echo "============= Running tleap (stage 2) ==================" >> solvated/log.log
        tleap -f tleap_2.in >> solvated/log.log 2>&1

        echo "============= ZAFF Zn bond check ==================" >> solvated/log.log
        python3 ${moduleDir}/resources/check_zaff.py solvated/system.prmtop solvated/system.inpcrd >> solvated/log.log 2>&1

        echo "============= 12-6-4 ion C4 terms ==================" >> solvated/log.log
        python3 ${moduleDir}/resources/add_ion_1264.py solvated/system.prmtop solvated/system.inpcrd ${md_config} >> solvated/log.log 2>&1
        """
}