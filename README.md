# MDFlow

A Nextflow pipeline for automated molecular dynamics (MD) simulations of protein complexes. MDFlow prepares each complex from a PDB file, equilibrates it, runs one or more production trajectories with OpenMM, and analyses the results. Complexes run in parallel, and the pipeline is built for HPC clusters with GPUs.

## Quick Start

```bash
nextflow run main.nf \
  -profile conda \
  --input_csv example/input/input.csv \
  --input_dir example/input/pdbs/
```

The first run is slow because Conda builds the environment from `envs/env.yml`.

## Pipeline Overview

MDFlow runs four stages. Setup runs once per complex; its output is then copied into `trajs_per_systems` independent trajectories (default 2).

1. **System setup**: cleans and repairs the structure, assigns protonation states, parameterizes ligands if there are any, solvates the system and minimizes its energy.
2. **Equilibration**: NVT heating with position restraints, then NPT equilibration while the restraints are released in steps.
3. **Production**: unrestrained MD with trajectory recording.
4. **Analysis**: plots of the energy and temperature over time for each trajectory and for each complex.

## Requirements

- **Nextflow** ≥ 25.10.2
- **Conda** or **Singularity/Apptainer**
- **GPU with CUDA** (recommended). OpenMM uses the CUDA platform if one is available. Otherwise it falls back to the fastest platform it can find, which is much slower.

The software environment (`envs/env.yml`) includes OpenMM, AmberTools (tleap, antechamber, parmchk2), PDBFixer, PROPKA, reduce, MDAnalysis and PyRosetta. These optional parts carry their own conditions:

- **PyRosetta** is only used if `run_fastrelax: true`. It is installed from the RosettaCommons conda channel and has its own license terms (free for non-commercial use).
- **dimorphite-dl** is only used if `ligand_parameterization.protonate: true`.

## Input

### CSV format

| Column | Required | Description |
|---|---|---|
| `name` | Yes | Unique identifier for the complex. Used for output directory names. |
| `pdb_path` | Yes | Path to the PDB file, relative to `--input_dir` |
| `ligand_chains` | No | Chain ID(s) of the binder/ligand protein, e.g. `A` |
| `receptor_chains` | No | Chain ID(s) of the receptor, e.g. `"[""B""]"` |
| `ligand_resname` | No | Residue name of a small-molecule ligand to parameterize. If left blank, ligands that have a template in `assets/ligand_templates/` are detected automatically. |
| `ligand_smiles` | No | SMILES string for the small-molecule ligand (used for protonation/charge assignment) |

All other columns are kept and stored in each system's `system_data.pkl`. See `example/input/input.csv` for an example.

## Configuration

All simulation settings live in `conf/md.yaml`. To change them, edit that file. There is no command-line override.

| Section | Key settings (defaults) |
|---|---|
| `shared` | `temperature` 298.15 K, `timestep` 2 fs, `friction` 1 ps⁻¹, `nonbonded_cutoff` 1.0 nm |
| `system_setup` | `forcefield` ff19SB, `water_forcefield` OPC, `solvation_padding` 15 Å, `ionic_strength` 0.15 M, `minimization_steps` 1000, `run_fastrelax` false, `protonation_pH` 7.4, `protonation_pka_margin` 1.0, `trajs_per_systems` 2 |
| `ligand_parameterization` | GAFF2 atom types, AM1-BCC charges, optional dimorphite-dl protonation, `net_charge_override` |
| `equilibration` | `nvt_time` 200 ps × 8 heating stages from 10 K; `npt_time` 500 ps per restraint stage; `restraint_schedule` 500 → 0 kJ/mol/nm² |
| `production` | `production_time` (ps), `trajectory_write_frequency` (ps) |

> **Note:** set `production.production_time` to the trajectory length you actually want. The value in the repository is kept short for testing.

For details on how protonation states are assigned, see [`PROTONATION_CHANGES.md`](PROTONATION_CHANGES.md).

Process resources (CPUs, memory, time, retries) are set in `conf/base.config` or in your cluster config.

## Running the Pipeline

### Local (Conda)

Use this for testing or small datasets. See [Quick Start](#quick-start).

### Local (Singularity)

Build the container. `envs/build_container.sh` is a SLURM batch script that runs `singularity build --fakeroot`. Submit it with `sbatch`, or run it with `bash`:

```bash
cd envs
bash build_container.sh   # produces envs/env.sif from envs/Singularity.def
```

Then run:

```bash
nextflow run main.nf \
  -profile singularity \
  --singularity_container envs/env.sif \
  --input_csv example/input/input.csv \
  --input_dir example/input/pdbs/
```

### Cluster execution

Each complex and trajectory runs as its own job. To run on a cluster, write a config for your scheduler and pass it with `-c`. `conf/kaust.config` is a SLURM example for the KAUST Ibex cluster that requests V100/A100 GPUs for equilibration and production. Adapt the partition, GPU constraints and limits to your cluster.

```bash
nextflow run main.nf \
  -profile singularity \
  -c conf/kaust.config \
  --singularity_container /path/to/env.sif \
  --input_csv data/complexes.csv \
  --input_dir data/pdbs/
```

On a cluster, submit the `nextflow run` command itself as a long-running batch job.

### Resuming

Add `-resume` to restart a run from where it stopped. Task identity depends on each complex's row position in the CSV, so **only append new rows** to an existing CSV. Reordering or inserting rows causes those complexes to be recomputed.

When you no longer need to resume, delete the `work/` directory or run `nextflow clean -f` to free space. The `results/` directory has everything you need.

## Parameters

| Parameter | Required | Default | Description |
|-----------|----------|---------|-------------|
| `--input_csv` | Yes | – | Path to the input CSV file |
| `--input_dir` | Yes | – | Directory that `pdb_path` entries are resolved against |
| `--outdir` | No | `results` | Output directory |
| `--singularity_container` | With `-profile singularity` | – | Path to the Singularity SIF file |
| `--publish_dir_mode` | No | `copy` | How results are published (`copy`, `symlink`, …) |

## Output Structure

```
results/
├── {name}/
│   ├── system_setup/          # setup output: system.prmtop, system.inpcrd, intermediate PDBs, checkpoint, log
│   ├── analysis/              # energy/temperature plots
│   ├── traj_0/
│   │   ├── equilibration/     # NVT/NPT trajectories, after_equilibration.chk, stats.csv, log
│   │   └── production/        # prod.dcd, after_production.chk, stats.csv, log
│   └── traj_1/ …
└── pipeline_info/             # Nextflow execution report, timeline, trace and DAG
```

Each stage writes `log.log` (a running log for the system) and `system_data.pkl` (the CSV row plus metadata collected so far). Intermediate structures are numbered by step: `00_original.pdb`, `01_post_pdb_fixer.pdb`, `02_capped.pdb`, …, `07_energy_minimized.pdb`.

## Module Details

### System setup
1. Split the CSV into one task per complex and stage the PDB files
2. Detect small-molecule ligands. If any are found: extract them, optionally protonate them (dimorphite-dl) and parameterize them (antechamber/parmchk2, GAFF2, AM1-BCC)
3. Repair missing residues and atoms (PDBFixer)
4. Cap the termini
5. Optionally relax the structure with PyRosetta FastRelax (off by default)
6. Renumber residues, flip side chains with reduce and assign protonation states with PROPKA at `protonation_pH`
7. Clean the structure for Amber (pdb4amber)
8. Build the solvated, neutralized system with tleap (ff19SB + OPC water, plus GAFF2 for ligands)
9. Minimize the energy with OpenMM

### Equilibration
- **NVT**: heating from 10 K to the target temperature in stages, with position restraints
- **NPT**: restraints released step by step according to `restraint_schedule`
- Saves a checkpoint that production continues from

### Production
- Loads the equilibration checkpoint
- Runs unrestrained MD at the target temperature and pressure
- Writes the trajectory (DCD) and energy and system properties (`stats.csv`)

### Analysis
- Collects `stats.csv` from all trajectories of a complex
- Plots potential, kinetic and total energy and temperature (`pot_energy.png`, `kin_energy.png`, `tot_energy.png`, `temperature.png`): one overlay per complex, plus one plot per trajectory

## Troubleshooting

**A complex was skipped or failed:**
Check its `log.log` and the Nextflow work directory of the failed task (`nextflow log <run_name> -f 'process,status,hash'`). Common causes: a missing PDB file, chain IDs in the CSV that don't match, an unparameterizable ligand, or an energy explosion during equilibration or production.

**Out of memory or time limits:**
Increase the resources in `conf/base.config` or in your cluster config.

## Citation

If you use MDFlow, please also cite the tools it is built on: Nextflow, OpenMM, AmberTools, PDBFixer, PROPKA, reduce, MDAnalysis, and, if you use them, PyRosetta and dimorphite-dl.

## License

MDFlow is released under the [MIT License](LICENSE). This covers MDFlow's own code only. Third-party dependencies keep their own licenses; in particular, PyRosetta (used only if `run_fastrelax: true`) needs a separate license and is free for non-commercial use only.
