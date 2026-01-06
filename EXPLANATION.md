# mdflow Codebase Overview

This repository implements an nf-core/Nextflow pipeline for Molecular Dynamics (MD) on protein complexes. It orchestrates four main stages — system setup, equilibration, production, and post-production analysis — using Python tools built around OpenMM, PyRosetta, and PDBFixer, and publishes results along with standard Nextflow reports.

## Top-Level Layout
- `md/main.nf`: Top-level Nextflow workflow wiring the stages.
- `md/nextflow.config`: Global pipeline configuration, parameters, env, reports.
- `md/conf/base.config`: Baseline process resources, labels, and GPU toggle.
- `md/modules/*`: Modular Nextflow processes and their Python resource scripts:
  - `system_setup/`: CSV splitting + energy minimization and solvation.
  - `equilibration/`: NVT + NPT equilibration with restraints.
  - `production/`: Production MD run + trajectory and metrics output.
  - `analysis/`: MDAnalysis/TM-score driven trajectory analytics and metadata refresh.
- `md/python/`: Lightweight Python package (`mdflow`) with shared utilities.
- `data/`: Example datasets and preprocessing script(s).
- `postprocessing/`: Optional utilities (e.g., `collect_pickles.py`) for consolidating pipeline outputs.
- `results/`: Published outputs and Nextflow HTML reports (timeline/dag etc.).
- `run_md.sh`: SLURM job script to launch the pipeline.

## Workflow Orchestration (Nextflow)

### `md/main.nf`
- Imports module workflows/processes:
  - `SYSTEM_SETUP` from `modules/system_setup/main.nf`.
  - `equilibrate_systems` from `modules/equilibration/main.nf`.
  - `production` from `modules/production/main.nf`.
  - `analysis` from `modules/analysis/main.nf`.
- `workflow` graph:
  1. `system_setup = SYSTEM_SETUP()`
  2. `equilibrated = equilibrate_systems(system_setup)`
  3. `produced = production(equilibrated)`
  4. `analyzed = analysis(produced)`
- Publishes all stage outputs via `publish:` blocks (mirrors the emitted channels).

### `md/nextflow.config`
- Key `params`:
  - `input_csv`: required path to the input complexes CSV.
  - `outdir` (`results`), `publish_dir_mode` (`copy`).
  - `conda_env`: path to conda environment used by processes.
  - `calculation_batch_size`: controls CSV chunking in setup.
  - `trace_report_suffix`: timestamp injected into all report filenames for uniqueness.
- Sets `PYTHONPATH` to `md/python` so module scripts can import `mdflow`.
- Exports `PYTHONNOUSERSITE`, `R_PROFILE_USER`, `R_ENVIRON_USER`, and `JULIA_DEPOT_PATH` to keep environments reproducible.
- Enables Nextflow report generation: `timeline`, `report`, `trace`, `dag` → under `results/pipeline_info/*` with timestamp suffix.
- Profiles: `conda`, `singularity`, optional `gpu` run options; debugging toggles.
- Shell strictness (`-euo pipefail`) and process name validation.

### `md/conf/base.config`
- Defines resource profiles via `label`s:
  - `process_medium`, `process_long`, `process_gpu`, etc., and default retries.
- GPU usage controlled by `workflow.profile.contains('gpu')` → sets `accelerator`.

## Pipeline Stages and Their Files

### 1) System Setup — `md/modules/system_setup/main.nf`
- `process split_input_csv`:
  - Input: `path input_csv` (`params.input_csv`).
  - Output: `split_csvs/*.csv` (chunks sized by `params.calculation_batch_size`).
  - Python inline script: reads CSV header, writes chunked parts `part_0000.csv`, etc.
- `process system_setup`:
  - Conda env, `label 'process_medium'`.
  - Input: chunk CSV path.
  - Output: `complexes/*` (a directory per complex name).
  - Runs `resources/minimize_energy.py` with `--csv_file` and `--output_dir complexes`.
- `workflow SYSTEM_SETUP`:
  - Reads `file(params.input_csv)`.
  - Calls `split_input_csv` and limits to `.flatten().take(6)` (first six chunks as a cap).
  - Calls `system_setup` on these chunks.
  - Emits `minimized` channel (dirs under `complexes/NAME/`).

- `resources/minimize_energy.py` responsibilities:
  - For each row in the CSV (expects at least `name` and `pdb_path` columns):
    - Logs per-complex to `complexes/NAME/NAME.log` (via `mdflow.utils.add_complex_specific_logger`).
    - Loads and fixes PDB using PDBFixer (missing residues/atoms, nonstandard residues).
    - Relaxes structure using PyRosetta `FastRelax` and aligns back to start chain.
    - Adds hydrogens and solvates with OpenMM `Modeller` and `ForceField`.
    - Creates `Simulation` and minimizes energy; logs initial/final energy.
    - Writes final solvated minimized `NAME.pdb`.
    - Serializes row metadata to `NAME.pkl`.
  - Output per complex directory contains: `NAME.pdb`, `NAME.pkl`, `NAME.log`.

### 2) Equilibration — `md/modules/equilibration/main.nf`
- `process equilibrate_systems`:
  - Conda env, `label 'process_long'` + `label 'process_gpu'`.
  - Input: `path input_dirs` (each directory from setup stage).
  - Output: `complexes/*` (equilibrated directories under `complexes/NAME/`).
  - Runs `resources/equilibrate.py --input_dir . --output_dir complexes`.

- `resources/equilibrate.py` responsibilities:
  - For each subdirectory in `--input_dir` (i.e., each `NAME/`):
    - Verifies presence of `NAME.pdb`, `NAME.pkl`, `NAME.log`.
      - Regardless of outcome, `utils.copy_complex_files` first mirrors every file into the destination directory (plain copies, not symlinks) so downstream stages always see the latest artifacts.
      - Otherwise runs `equilibrate(name, input_subdir, output_base_dir)`.
  - `equilibrate(...)`:
    - Sets up per-complex logging, copying prior logs into the new output dir.
    - Loads `NAME.pdb` and starts simulation via `utils.simulation_startup`.
    - NVT equilibration with heavy-atom position restraints:
      - Builds a `CustomExternalForce` restraint.
      - Heats from 10 K → 298.15 K across 8 steps, stepping for `nvt_equil_time_in_ps`.
      - Reports `StateDataReporter` to stdout.
    - NPT equilibration:
      - Adds barostat and reinitializes context.
      - Gradually reduces restraint `k` following schedule, steps for `npt_equil_time_in_ps`.
      - Reports to stdout; removes barostat afterwards.
    - Saves checkpoint `NAME.chk` and writes equilibrated `NAME.pdb`.
    - Copies `NAME.pkl` forward from input.
  - Output per complex directory contains: `NAME.pdb`, `NAME.chk`, `NAME.pkl`, (and cumulative `NAME.log`).

### 3) Production — `md/modules/production/main.nf`
- `process production`:
  - Conda env with `label 'process_long'` and `label 'process_gpu'` so it can reuse the same GPU profile as equilibration.
  - Input/Output: consumes the equilibrated directories and produces another `complexes/NAME/` tree (actual publishing is handled centrally by the top-level `publish` block).
  - Runs `resources/production.py --input_dir . --output_dir complexes` inside the process work dir.

- `resources/production.py` responsibilities:
  - Walks every subdirectory below `--input_dir`, mirrors its files into the destination via `utils.copy_complex_files`, and only proceeds if `NAME.pdb`, `NAME.pkl`, `NAME.chk`, and `NAME.log` exist.
  - `production(name, input_dir, output_dir)`:
    - Initializes an OpenMM simulation from the equilibrated PDB and immediately restores the saved checkpoint so velocities/state match the end of NPT.
    - Uses `production_time_in_ps = 200` and `write_frequency_in_ps = 1` to derive total step counts.
    - Builds three reporters:
      - `StateDataReporter` to `stdout` for live monitoring.
      - `StateDataReporter` to CSV (`NAME.csv`) capturing step, energies, temperature, and runtime stats.
      - `DCDReporter` that writes only heavy atoms (non-hydrogen, non-solvent) to `NAME.dcd` for manageable trajectory sizes.
    - After the run, saves a fresh checkpoint (`NAME.chk`) and keeps the per-complex log appended via `mdflow.utils.add_complex_specific_logger`.
  - Output directories therefore contain the propagated PDB/PKL/log, the newly generated `NAME.dcd`, `NAME.csv`, and the updated checkpoint.

### 4) Analysis — `md/modules/analysis/main.nf`
- `process analysis`:
  - Conda env, `label 'process_low'` to keep analytics lightweight relative to simulation stages.
  - Input/Output: consumes production directories and produces another `complexes/NAME/` tree using `resources/analyze_dcd.py --input_dir . --output_dir complexes`.

- `resources/analyze_dcd.py` responsibilities:
  - Relies on MDAnalysis, `tmscoring`, and NumPy to interrogate trajectories. Each subdirectory is copied wholesale via `utils.copy_complex_files`, then validated for `NAME.dcd`, `NAME.pdb`, `NAME.pkl`, and `NAME.log` before any analysis runs.
  - Loads the pickled metadata (which should include `ligand_chains` and `receptor_chains` lists to define the interface) and builds an `MDAnalysis.Universe` across the PDB/DCD pair.
  - Calculates several trajectory summaries between the first and last frames:
    - TM-score (`calculate_tm`) using TM-align scoring from the `tmscoring` package.
    - Interface RMSD (`calculate_interface_rmsd`) across receptor residues within 5 Å of the ligand interface.
    - Change in radius of gyration (`calculate_diff_radius_of_gyration`).
    - Normalized change in ligand↔receptor center-of-mass distance (`calculate_diff_com_distance`).
    - Normalized change in ligand↔receptor contact counts (`calculate_contact_score`) using `MDAnalysis.analysis.contacts`.
  - Logs these calculations through the per-complex logger and rewrites `NAME.pkl` (currently unchanged, ready for future enrichment) alongside the copied structural artifacts.
  - Complexes missing any prerequisites are skipped with warnings so that later stages can inspect partially processed directories.

## Shared Python Utilities — `md/python/mdflow/utils.py`
- `serialize_simulation` / `deserialize_simulation`: Save/load OpenMM `Simulation` state (system/integrator XML + checkpoint) to dict.
- `get_forcefield`: AMBER19SB protein + TIP3P water forcefields.
- `simulation_startup(topology, positions)`: Build `System`, `Integrator` (Langevin, 298.15 K, 2 fs) and `Simulation`, set positions.
- `add_complex_specific_logger(logger, name, log_file_path)`: Attach per-complex file handler for cumulative logging; returns handler to clean up.
- `copy_complex_files(...)`: Recursively copy every file from an input directory into the destination via `shutil.copy2`, ensuring downstream stages always see the freshest artifacts even when computation is skipped.

## Data and Launching
- `data/overath.csv`: Example complexes input (names + PDB paths); `overath_preprocessed.py` is a large helper script for generating `overath_preprocessed.csv` referenced by `run_md.sh`.
- `run_md.sh`: SLURM script loading Java and running:
  ```bash
  nextflow run md/main.nf --input_csv data/overath_preprocessed.csv \
    -profile conda \
    -c md/conf/kaust.config
  ```
  Adjust profiles and configs as needed (e.g., `gpu`).
- The analysis stage expects ligand/receptor chain annotations in the metadata (`ligand_chains` and `receptor_chains` columns containing space- or comma-separated chain IDs) so that TM-score, COM, and contact calculations can target the proper interface.

## Postprocessing Utilities
- `postprocessing/collect_pickles.py` walks any directory tree of per-complex outputs (for example `results/analyzed/complexes/`) and aggregates every `.pkl` dictionary into a single pandas DataFrame.
  - Basic usage:
    ```bash
    python postprocessing/collect_pickles.py --input_dir results/analyzed/complexes
    ```
    This writes `results/analyzed/complexes/aggregated_pickles.csv` and logs the resulting table shape.
  - Optional flags:
    - `--output_csv <path>` and/or `--output_parquet <path>` to control export locations.
    - `--keep-nested` to avoid flattening nested dictionaries (default behavior flattens nested dict keys using dot notation such as `analysis.tm_score`).
    - `--fail-on-error` to stop immediately if a malformed pickle is encountered instead of skipping it.

## Data Flow Summary
1. Input CSV (`params.input_csv`) → chunked parts by `split_input_csv`.
2. Each chunk → `system_setup` → per-complex dirs with minimized solvated `PDB`, `PKL`, `LOG`.
3. Equilibration consumes setup dirs → writes equilibrated `PDB`, `CHK`, updates `LOG`, copies `PKL`.
4. Production consumes equilibrated dirs → writes `DCD` trajectory, `CSV` metrics, `CHK`, carries forward `PKL`, updates `LOG`.
5. Analysis consumes production dirs → runs MDAnalysis/TM-score calculations (TM-score, interface RMSD, ΔRg, normalized COM/contact deltas), logs the values, and recopies the structural artifacts plus refreshed PKL to its output tree.
6. Nextflow publishes outputs to `results/` and HTML/text reports under `results/pipeline_info/`.

## Notable Conventions and Assumptions
- Per-complex directories named by `row['name']` from the CSV; files named `NAME.ext`.
- Logging is cumulative per complex: setup → equilibration → production → analysis.
- GPU labeling is enabled in `equilibration` via `process_gpu`; actual GPU usage depends on profile.
- Stage modules all emit `complexes/*` directories; publishing to `results/` is coordinated centrally inside `md/main.nf` via the `publish` block instead of per-process `publishDir`s.
- `SYSTEM_SETUP` currently caps to first 6 split files via `.take(6)` (tunable).

## How Files Relate
- Nextflow `.nf` files orchestrate channels between stages; each stage wraps a Python script that reads/writes standardized per-complex artifacts.
- Python `resources/*.py` in each module implement the compute for that stage, leveraging shared helpers from `md/python/mdflow/utils.py`.
- `md/nextflow.config` provides runtime parameters and ensures `md/python` is importable via `PYTHONPATH`.
- `md/conf/base.config` defines resource usage policies consumed by process labels in module `.nf` files.
- The `work/` directory is Nextflow’s execution sandbox; final artifacts are copied to `results/` through the workflow-level `publish` block.

## Quick Start (Local/Cluster)
- Prepare a CSV like `data/overath_preprocessed.csv` with columns `name,pdb_path,...`.
- Run on conda profile:
  ```bash
  nextflow run md/main.nf --input_csv path/to/input.csv -profile conda
  ```
- Optional: add `-profile gpu` and site-specific config `-c md/conf/kaust.config`.
- Outputs will be under `results/` plus Nextflow reports in `results/pipeline_info/`.

## Maintenance Tips
- When adding new analysis stages, create a new `md/modules/<stage>/` with a `main.nf` process and `resources/*.py`, then include it in `md/main.nf`.
- Keep per-complex artifact naming consistent (`NAME.ext`) to maintain stage compatibility.
- Update `md/python/mdflow/utils.py` if forcefields, reporters, or logging conventions change.
- Validate `params.conda_env` or profiles to match your environment; for containers, use `profiles.singularity`.
