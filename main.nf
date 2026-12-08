include { SYSTEM_SETUP } from './subworkflows/system_setup/main.nf'
include { EQUILIBRATE } from './subworkflows/equilibration/main.nf'
include { RUN_PRODUCTION } from './subworkflows/production/main.nf'
include { ANALYSE } from './subworkflows/analysis/main.nf'


def reportDroppedSystems(expected, progress, n_trajectories) {
    // In dependency order: the first step without output is where it failed.
    def setup_steps = [
        'process_row', 'fix_pdb', 'extract_glycans', 'extract_ligand',
        'cap_termini', 'relax', 'protonate', 'clean', 'prepare_glycans',
        'protonate_ligand', 'parameterize_ligand', 'solvate', 'minimize_energy'
    ]

    def reached = [:]
    def n_equilibrated = [:]
    progress.each { step, name ->
        if (step == 'equilibrate') {
            n_equilibrated[name] = (n_equilibrated[name] ?: 0) + 1
        } else {
            reached.get(name, [] as Set) << step
        }
    }

    def names = expected.unique(false)
    def dropped = []
    names.each { name ->
        def steps = reached.get(name, [] as Set)
        def failed_at = setup_steps.find { step -> !(step in steps) }
        def n_eq = n_equilibrated.get(name, 0)
        if (failed_at) {
            dropped << [name, failed_at]
        } else if (n_eq < n_trajectories) {
            dropped << [name, "equilibrate (${n_eq}/${n_trajectories} trajectories done)"]
        }
    }

    if (!dropped) {
        log.info "All ${names.size()} systems completed."
        return
    }

    def report = file("${params.outdir}/pipeline_info/dropped_systems_${params.trace_report_suffix}.tsv")
    report.parent.mkdirs()
    report.text = "name\tfailed_at\n" + dropped.collect { row -> row.join('\t') }.join('\n') + '\n'

    def width = dropped.collect { row -> row[0].size() }.max()
    def table = dropped.collect { name, step -> "  ${name.padRight(width)}  ${step}" }.join('\n')
    def message = "${dropped.size()}/${names.size()} system(s) dropped out (failed tasks were skipped):\n"
    message += table + '\n'
    message += "Find a failed task's work dir with: grep '<step> (<name>)' .nextflow.log\n"
    message += "(process_row is tagged by CSV chunk, not name.) Saved to ${report}"
    log.warn(message)
}


workflow {
    main:
        if (!params.input_csv) { error "Missing required parameter: --input_csv" }
        if (!params.input_dir) { error "Missing required parameter: --input_dir" }
        if (workflow.containerEngine == 'singularity' && !params.singularity_container) {
            error "Missing required parameter: --singularity_container when using the Singularity profile"
        }

        setup = SYSTEM_SETUP()
        system_setup = setup.systems
        
        md_config = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/conf/md.yaml").text)
        n_trajectories = md_config["system_setup"]["trajs_per_systems"] as Integer

        replicated = system_setup.flatMap { id, sys_dir ->
            (0..<n_trajectories).collect { traj_index ->
                def meta = [id: "${id}_traj_${traj_index}", name: id, traj_index: traj_index]
                tuple(meta, n_trajectories, sys_dir)
            }
        }

        equilibrated = EQUILIBRATE(replicated)

        // Report systems that dropped out (maps stop combine() flattening).
        expected_names = channel.fromPath(params.input_csv)
            .splitCsv(header: true)
            .map { row -> row.name }
            .toList()
        all_progress = setup.progress
            .mix(equilibrated.map { meta, _size, _files -> tuple('equilibrate', meta.name) })
            .toList()
        expected_names.map { names -> [names: names] }
            .combine(all_progress.map { p -> [progress: p] })
            .subscribe { e, p -> reportDroppedSystems(e.names, p.progress, n_trajectories) }

        produced = RUN_PRODUCTION(equilibrated)
        analyzed = ANALYSE(produced)

     publish:
        system_setup = system_setup 
        equilibrated = equilibrated
        produced = produced
        analyzed = analyzed
 }

output {
    system_setup {
        mode params.publish_dir_mode
        path { id, files ->
            files >> "${id}/" }
    }
    equilibrated {
        mode params.publish_dir_mode
        path { meta, size, files ->
            files >> "${meta.name}/traj_${meta.traj_index}/" }
    }
    produced {
        mode params.publish_dir_mode
        path { meta, size, files ->
            files >> "${meta.name}/traj_${meta.traj_index}/" }
    }
    analyzed {
        mode params.publish_dir_mode
        path { name, files -> files >> "${name}/" }
    }
}