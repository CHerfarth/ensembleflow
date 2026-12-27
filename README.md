# EnsembleFlow

A Nextflow pipeline for automated molecular dynamics (MD) simulations of protein complexes. EnsembleFlow prepares each complex from a PDB file, equilibrates it, runs one or more production trajectories with OpenMM, and analyses the results. Complexes run in parallel, and the pipeline is built for HPC clusters with GPUs.

## Quick Start

```bash
nextflow run main.nf \
  -profile conda \
  --input_csv example/input/input.csv \
  --input_dir example/input/pdbs/
```

The first run is slow because Conda builds the environment from `envs/env.yml`.

> **Run time:** with the settings in `conf/md.yaml`, equilibration alone is about 5 ns per trajectory (8 × 200 ps NVT heating + 7 × 500 ps NPT). That takes minutes to hours on a GPU, but days on a CPU. For a quick smoke test without a GPU, lower `equilibration.nvt_time`, `heating_stages` and `npt_time` (e.g. to 2 ps, 2 and 2 ps) before running.

The example input runs one complex (`p53_AF2_82`) with two trajectories.

## Pipeline Overview

EnsembleFlow runs four stages. Setup runs once per complex; its output is then copied into `trajs_per_systems` independent trajectories (default 2).

1. **System setup**: cleans and repairs the structure, assigns protonation states, parameterizes ligands if there are any, solvates the system and minimizes its energy.
2. **Equilibration**: NVT heating with position restraints, then NPT equilibration while the restraints are released in steps.
3. **Production**: unrestrained MD with trajectory recording.
4. **Analysis**: plots of the energy and temperature over time for each trajectory and for each complex.

## Requirements

- **Nextflow** ≥ 25.10.2 (enforced by the pipeline)
- **Conda** or **Singularity/Apptainer**
- **Linux (x86_64) or macOS (Intel or Apple Silicon)**. On Windows, use WSL. On Linux ARM (aarch64), PyRosetta is not available: remove the `pyrosetta` line from `envs/env.yml` (it is only needed for `run_fastrelax: true`).
- **GPU with CUDA** (recommended). OpenMM uses the CUDA platform if one is available. Otherwise it falls back to the fastest platform it can find, which is much slower.

The software environment (`envs/env.yml`) includes OpenMM, AmberTools (tleap, cpptraj, antechamber, parmchk2, reduce), PDBFixer, PROPKA, MDAnalysis, RDKit, dimorphite-dl and PyRosetta. Two of them are only used by optional steps:

- **PyRosetta** is only used if `run_fastrelax: true`. It is installed from the RosettaCommons conda channel and has its own license terms (free for non-commercial use).
- **dimorphite-dl** is only used if `ligand_parameterization.protonate: true`.

## Input

### CSV format

| Column | Required | Description |
|---|---|---|
| `name` | Yes | Unique identifier for the complex. Used for output directory names. |
| `pdb_path` | Yes | Path to the PDB file, relative to `--input_dir` |
| `ligand_chains` | No | Chain ID(s) of the binder/ligand protein: a single ID such as `A`, or a JSON list such as `"[""A"",""C""]"` |
| `receptor_chains` | No | Chain ID(s) of the receptor, same format, e.g. `"[""B""]"` |
| `ligand_resname` | No | Residue name of a small-molecule ligand to parameterize. If left blank, ligands that have a template in `assets/ligand_templates/` are detected automatically. |
| `ligand_smiles` | No | SMILES string for the small-molecule ligand (used for protonation/charge assignment) |

If `ligand_chains` or `receptor_chains` is set, **all chains not listed in either column are removed** before simulation. Leave both empty to keep every chain.

All other columns are kept and stored in each system's `system_data.pkl`. See `example/input/input.csv` for an example.

### Example data

The structures in `example/input/pdbs/` are protein–protein complexes from the [PPB-Affinity dataset](https://doi.org/10.1038/s41597-024-03997-4). `example/input/input.csv` uses one of them; add rows to run more. None of them contains a small-molecule ligand, so the example does not exercise ligand parameterization.

## Configuration

All simulation settings live in `conf/md.yaml`. To change them, edit that file. There is no command-line override.

| Section | Key settings (defaults) |
|---|---|
| `shared` | `temperature` 298.15 K, `timestep` 2 fs, `friction` 1 ps⁻¹, `nonbonded_cutoff` 1.0 nm |
| `system_setup` | `forcefield` ff19SB, `water_forcefield` OPC, `solvation_padding` 15 Å, `ionic_strength` 0.15 M, `minimization_steps` 1000, `run_fastrelax` false, `protonation_pH` 7.4, `protonation_pka_margin` 1.0, `trajs_per_systems` 2 |
| `ligand_parameterization` | GAFF2 atom types, AM1-BCC charges, optional dimorphite-dl protonation, `net_charge_override` |
| `equilibration` | `nvt_time` 200 ps × 8 heating stages from 10 K; `npt_time` 500 ps per restraint stage; `restraint_schedule` 500 → 0 kJ/mol/nm² |
| `production` | `production_time` (ps), `trajectory_write_frequency` (ps) |

> **Note:** set `production.production_time` to the trajectory length you actually want. The value in the repository (1 ps, one frame) is kept short for testing, so the analysis plots it produces contain a single point.

Protonation: PROPKA predicts pKa values at `protonation_pH`. ASP, GLU, LYS and CYS only change state (ASH, GLH, LYN, CYM) when the predicted pKa is past the pH by more than `protonation_pka_margin`; HIS becomes HIP whenever its pKa is above the pH, otherwise its tautomer is taken from reduce. Residues whose pKa lies within the margin are logged as warnings.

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

The build needs `--fakeroot` support, takes a while because it solves the Conda environment inside the image, and produces an image of about 9 GB.

Then run:

```bash
nextflow run main.nf \
  -profile singularity \
  --singularity_container envs/env.sif \
  --input_csv example/input/input.csv \
  --input_dir example/input/pdbs/
```

### Cluster execution

Each complex and trajectory runs as its own job. To run on a cluster, write a config for your scheduler and pass it with `-c`. `conf/kaust.config` is a SLURM example for the KAUST Ibex cluster that requests an A100 GPU for each OpenMM step (minimization, equilibration, production). Adapt the partition, GPU constraints and limits to your cluster.

The OpenMM steps carry the `process_gpu` label. Nextflow's SLURM and local executors do not request GPUs on their own, so on SLURM add `--gres=gpu:1` (and any GPU constraint) to `clusterOptions` for that label, as `conf/kaust.config` does. Request the same GPU model for all steps: OpenMM checkpoints, which production restarts from, are not guaranteed to load on different GPU hardware.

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
│   ├── system_setup/          # setup output: system.prmtop, intermediate PDBs, after_energy_minimization.chk, log
│   ├── analysis/              # energy/temperature plots
│   ├── traj_0/
│   │   ├── equilibration/     # NVT/NPT trajectories, after_equilibration.chk, stats.csv, log
│   │   └── production/        # prod.dcd, after_production.chk, stats.csv, log
│   └── traj_1/ …
└── pipeline_info/             # Nextflow execution report, timeline, trace and DAG
```

Each stage writes `log.log` (a running log for the system) and `system_data.pkl` (the CSV row plus metadata collected so far). Intermediate structures are numbered by step: `00_original.pdb`, `01_post_pdb_fixer.pdb`, `02_capped.pdb`, `03_post_fast_relax.pdb`, `03b_glycans_merged.pdb`, `04a_renumbered.pdb`, `04b_reduce_flip.pdb`, `04c_post_propka.pdb`, `04d_ligand_stripped.pdb`, `04e_with_ter.pdb`, `05_prepareforleap.pdb`, `06_tleap_solvated.pdb` and `07_energy_minimized.pdb`; equilibration adds `08_after_nvt.pdb` and `09_after_npt.pdb`. `03_post_fast_relax.pdb` is written even when FastRelax is off; it is then an unchanged copy of the capped structure. `03b_glycans_merged.pdb` is the relaxed structure with the glycans added back (an unchanged copy if there are none).

## Module Details

### System setup
1. Split the CSV into one task per complex and stage the PDB files
2. Detect small-molecule ligands. If any are found: extract them, optionally protonate them (dimorphite-dl) and parameterize them (antechamber/parmchk2, GAFF2, AM1-BCC)
3. Repair missing residues and atoms (PDBFixer)
4. Cap the termini
5. Optionally relax the structure with PyRosetta FastRelax (off by default; not supported for systems with glycans)
6. Add the glycans back (extracted from the input PDB before repair), renumber residues, flip side chains with reduce and assign protonation states with PROPKA at `protonation_pH`
7. Prepare the structure for Amber: strip the ligand, write TER records and run cpptraj prepareforleap (disulfides, GLYCAM names, residue numbering)
8. Build the solvated, neutralized system with tleap (ff19SB + OPC water, plus GAFF2 for ligands)
9. Minimize the energy with OpenMM

### Equilibration
- **NVT**: heating from 10 K to the target temperature in stages, with position restraints
- **NPT**: restraints released step by step according to `restraint_schedule`
- Saves a checkpoint that production continues from

### Production
- Loads the equilibration checkpoint
- Runs unrestrained MD at the target temperature with a Langevin thermostat at constant volume (NVT; the box size comes from the end of NPT equilibration)
- Writes the trajectory (DCD) and energy and system properties (`stats.csv`)

### Analysis
- Collects `stats.csv` from all trajectories of a complex
- Plots potential, kinetic and total energy and temperature (`pot_energy.png`, `kin_energy.png`, `tot_energy.png`, `temperature.png`): one overlay per complex, plus one plot per trajectory

## Troubleshooting

**A complex was skipped or failed:**
Errors inside a step are written to the complex's `log.log` and the remaining steps for that complex are skipped, but the Nextflow task itself still succeeds. A run that reports success can therefore still contain failed complexes: check `log.log` (search for `ERROR`) and, if needed, the task's work directory (`nextflow log <run_name> -f 'process,status,hash'`). Common causes: a missing PDB file, chain IDs in the CSV that don't match, an unparameterizable ligand, or an energy explosion during equilibration or production.

**Out of memory or time limits:**
Increase the resources in `conf/base.config` or in your cluster config.

## Testing

The system setup subworkflow has an [nf-test](https://www.nf-test.com/) test that runs it on the example input and compares the outputs to a stored snapshot:

```bash
nf-test test
```

It uses the `conda` profile by default (set in `nf-test.config`).

## Citation

If you use EnsembleFlow, please also cite the tools it is built on: Nextflow, OpenMM, AmberTools, PDBFixer, PROPKA, reduce, MDAnalysis, and, if you use them, PyRosetta and dimorphite-dl.

If you use the example structures, cite PPB-Affinity: Liu, H. et al. PPB-Affinity: Protein-Protein Binding Affinity dataset for AI-based protein drug discovery. *Scientific Data* **11**, 1316 (2024). https://doi.org/10.1038/s41597-024-03997-4

## License

EnsembleFlow is released under the [MIT License](LICENSE). This covers EnsembleFlow's own code only. Third-party dependencies keep their own licenses; in particular, PyRosetta (used only if `run_fastrelax: true`) needs a separate license and is free for non-commercial use only.
