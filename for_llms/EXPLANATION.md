# mdflow Codebase Overview

This repository implements an nf-core/Nextflow pipeline for Molecular Dynamics (MD) on protein complexes. It orchestrates four main stages — system setup, equilibration, production, and post-production analysis — using Python tools built around OpenMM, PyRosetta, and PDBFixer, and publishes results using Nextflow DSL2 output blocks and standard Nextflow reports.

## Top-Level Layout
- `main.nf`: Top-level Nextflow workflow wiring the stages.
- `just_analyse.nf`: Alternative workflow for running only the analysis stage on existing production outputs.
- `nextflow.config`: Global pipeline configuration, parameters, env, reports.
- `conf/base.config`: Baseline process resources, labels, and GPU toggle.
- `conf/md.yaml`: MD simulation parameters (temperature, timesteps, production time, etc.) passed to all Python scripts.
- `conf/md_clean.yaml`: Alternative MD configuration with different minimization steps.
- `modules/*`: Modular Nextflow processes and their Python resource scripts:
  - `system_setup/`: CSV splitting, PDB file staging, energy minimization and solvation.
  - `equilibration/`: NVT + NPT equilibration with restraints.
  - `production/`: Production MD run + trajectory and metrics output.
  - `analysis/`: MDAnalysis/TM-score driven trajectory analytics and metadata refresh.
- `python/`: Lightweight Python package (`mdflow`) with shared utilities.
- `example/`: Example datasets including input CSV and PDB files.
- `deprecated/`: Deprecated utilities including postprocessing scripts (e.g., `collect_pickles.py`) for consolidating pipeline outputs.

## Workflow Orchestration (Nextflow)

### `main.nf`
- Imports module workflows/processes:
  - `SYSTEM_SETUP` from `modules/system_setup/main.nf`.
  - `EQUILIBRATE` from `modules/equilibration/main.nf`.
  - `RUN_PRODUCTION` from `modules/production/main.nf`.
  - `ANALYSE` from `modules/analysis/main.nf`.
- Validates required parameters:
  - `params.input_csv` must be specified.
  - `params.outdir` must be specified.
  - When using Singularity profile, `params.singularity_container` must be provided.
- `workflow` execution chain:
  1. `SYSTEM_SETUP()` → emits `minimized` channel
  2. `EQUILIBRATE(minimized)` → emits `equilibrated` channel
  3. nextflow.config`
- Enables Nextflow DSL2 output feature: `nextflow.preview.output = true`
- Key `params`:
  - `input_csv`: required path to the input complexes CSV.
  - `analysis_indir`: required for `just_analyse.nf` workflow (directory with production outputs).
  - `outdir`: output directory (default: `'example/output'`).
  - `indir`: input directory for PDB files (default: `'example/input'`), used by system setup for resolving PDB paths.
  - `publish_dir_mode`: controls how files are published (default: `'copy'`).
  - `calculation_batch_size`: controls CSV chunking in setup (default: 5).
  - `md_config_file`: path to MD simulation configuration YAML (default: `'conf/md.yaml'`).
  - Container parameters:
    - `conda_container`: conda environment file path.
    - `singularity_container`: path to Singularity SIF container.
    - `docker_container`: Docker image name.
- Sets `PYTHONPATH` to `${projectDir}/python` so module scripts can import `mdflow`.
- Exports `PYTHONNOUSERSITE`, `R_PROFILE_USER`, `R_ENVIRON_USER`, and `JULIA_DEPOT_PATH` to keep environments reproducible.
- Enables Nextflow report generation: `timeline`, `report`, `trace`, `dag` → under `${params.outdir}/pipeline_info/*`.
- Profiles:
  - `conda`: Uses conda environment from `envs/env.yml`.
  - `singularity`: Uses Singularity container with `--nv` flag for NVIDIA GPU support and bind mount for python directory.
  - `docker`: Uses Docker container.
- Shell strictness (`-euo pipefail`) and process name validation.
- Manifest section with pipeline metadata: name, author, contributors, homepage, version, etcir}/*", type: 'dir')`.
- Only runs `ANALYSE` workflow on the provided directories.
- Publishes results to `${params.outdir}/analyzed`.

### `md/nextflow.config`
- Key `params`:
  - `conf/base.config`
- Defines resource profiles via `label`s:
  - `process_medium`, `process_long`, `process_gpu`, etc., and default retries.
- GPU usage controlled by `workflow.profile.contains('gpu')` → sets `accelerator`.

### `conf/md.yaml` and `conf/md_clean.yaml`
**Critical:** These YAML files control ALL simulation parameters and are passed to every Python script via the `--md_config` argument.
odules/system_setup/main.nf`

This module implements a three-process workflow: CSV splitting, PDB file staging, and system setup with energy minimization.

- `process split_input_csv`:
  - Input: `path input_csv` (`params.input_csv`).
  - Output: `split_csvs/*.csv` (chunks sized by `params.calculation_batch_size`).
  - Python inline script: reads CSV header, writes chunked parts `part_0000.csv`, etc.
  
- `process prepare_pdb_inputs`:
  - **Purpose**: Rewrites CSV to use local filenames and extracts PDB paths for staging.
  - Input: chunked CSV from `split_input_csv`.
  - Output:
    - `modified_csvs/*.csv`: CSV with `pdb_path` column rewritten to `${index}_${basename}` format.
    - `pdb_paths.txt`: List of original PDB paths (one per line) for staging.
  - Uses `--indir` parameter to resolve relative PDB paths.
  
- `pLoads MD configuration from YAML file (via `mdflow.utils.load_md_config`).
  - For each row in the CSV (expects columns including `pdb_name`, `target_id`, `binder`, and optionally `ligand_chains`, `receptor_chains`):
    - Logs per-complex to `complexes/NAME/NAME.log` (via `mdflow.utils.add_complex_specific_logger`).
    - Resolves PDB path from `--pdb_dir` using the rewritten `pdb_path` column (e.g., `0_complex.pdb`).
    - Loads and fixes PDB using PDBFixer (missing residues/atoms, nonstandard residues).
    - Relaxes structure using PyRosetta `FastRelax` with parameters from MD config:
      - `fastrelax_max_iter`: 200 iterations
      - `fastrelax_min_type`: "lbfgs_armijo_nonmonotone"
      - `fastrelax_constrain_to_start`: true
      - Aligns relaxed pose back to start chain and copies B-factors.
    - Adds hydrogens and odules/equilibration/main.nf`
- `process equilibrate_systems`:
  - Conda/container env, `label 'process_long'` + `label 'process_gpu'` (GPU-accelerated).
  - Input: 
    - `path input_dirs` (each directory from setup stage)
    - MD config file (`conf/md.yaml`)
    - Python resource scripts
  - Output: `complexes/*` (equilibrated directories under `complexes/NAME/`).
  - Loads MD configuration from YAML file.
  - Detects and logs OpenMM platform (CUDA, OpenCL, CPU, etc.).
  - For each subdirectory in `--input_dir` (i.e., each `NAME/`):
    - Verifies presence of `NAME.pdb`, `NAME.pkl`, `NAME.log`.
    - Regardless of outcome, `utils.copy_complex_files` first mirrors every file into the destination directory (plain copies, not symlinks) so downstream stages always see the latest artifacts.
    - If files valid, runs `equilibrate(name, input_subdir, output_base_dir, md_config)`.
  - `equilibrate(...)`:
    - Sets up per-complex logging, copying prior logs into the new output dir.
    - Loads `NAME.pdb` and starts simulation via `utils.simulation_startup`.
    - **NVT equilibration** with heavy-atom position restraints:
      - Builds a `CustomExternalForce` restraint with force constant from config (10.0 kJ/(mol·nm²)).
      - Heats from 10 K → 298.15 K across 8 steps using smooth temperature ramp (`np.linspace`).
      - Sets velocities only once at first temperature (not reset per stage).
      - Each temperature stage runs for `nvt_equil_time` from config (0.5 ps).
      - Reports `StateDataReporter` to stdout (tab-separated).
    - **NPT equilibration**:
      - Adds `MonteCarloBarostat` (1 bar) and reinitializes context.
      - Gradually reduces restraint force constant following 7-stage schedule from config.
      - Each stage runs for `npt_equil_time` from config (0.5 ps, total 3.5 ps)
- Key difference:
  - `md.yaml`: `minimization_steps`: 100
  - `md_clean.yaml`: `minimization_steps`: 500

- NPT equilibration restraint schedule (7 stages):
  - Gradually reduces force constant from 10.0 to 0.0 kJ/(mol·nm²)
  - Each stage runs for 0.5 ps (total NPT: 3.5 ps)
  - `trace_report_suffix`: timestamp injected into all report filenames for uniqueness.
- Sets `PYTHONPATH` to `md/python` so module scripts can import `mdflow`.
- Exports `PYTHONNOUSERSITE`, `R_PROFILE_USER`, `R_ENVIRON_USER`, and `JULIA_DEPOT_PATH` to keep environments reproducible.
- Enables Nextflow report generation: `timeline`, `report`, `trace`, `dag` → under `results/pipeline_info/*` with timestamp suffix.
- Profiles: `conda`, `odules/production/main.nf`
- `process production`:
  - Conda/container env with `label 'process_long'` and `label 'process_gpu'` (GPU-accelerated like equilibration).
  - Input: 
    - Equilibrated directories
    - MD config file (`conf/md.yaml`)
    - Python resource scripts
  - Loads MD configuration from YAML file.
  - Walks every subdirectory below `--input_dir`, mirrors its files into the destination via `utils.copy_complex_files`, and only proceeds if `NAME.pdb`, `NAME.pkl`, `NAME.chk`, and `NAME.log` exist.
  - `production(name, input_dir, output_dir, md_config)`:
    - Initializes an OpenMM simulation from the equilibrated PDB.
    - **Immediately loads checkpoint** to restore velocities/state from end of NPT equilibration.
    - Uses `production_time` from config (1.0 ps, not 200 ps) and `write_frequency` (500 steps) to derive total step counts.
    - Builds three reporters:
      - `StateDataReporter` to `stdout` for live monitoring (tab-separated).
      - `StateDataReporter` to CSV (`NAME.csv`) capturing step, energies, temperature, volume, and runtime stats (comma-separated).
      - `DCDReporter` that writes **only heavy atoms** (non-hydrogen, non-solvent) to `NAME.dcd` for manageable trajectory sizes:
        - Selection: `"not (element H) and not (resname HOH or resname NA or resname CL)"`
        - Reports evodules/analysis/main.nf`
- `process analysis`:
  - Conda/container env, `label 'process_low'` to keep analytics lightweight relative to simulation stages.
  - Input: 
    - Production directories
    - MD config file (`conf/md.yaml`)
    Loads MD configuration from YAML file.
  - Relies on MDAnalysis, NumPy, and custom TM-score implementation to interrogate trajectories.
  - Each subdirectory is copied wholesale via `utils.copy_complex_files`, then validated for `NAME.dcd`, `NAME.pdb`, `NAME.pkl`, and `NAME.log` before any analysis runs.
  - Loads the pickled metadata (which should include `ligand_chains` and `receptor_chains` as JSON array strings like `"[\"A\", \"B\"]"` to define the interface).
  - **Universe loading procedure** (critical for heavy-atom-only DCD):
    1. Load full universe from PDB topology.
    2. Select heavy atoms: `"not (element H) and not (resname HOH or resname NA or resname CL)"` (same as DCD writing).
    3. Create new merged universe with only heavy atoms.
    4. Load DCD trajectory into this universe (ensures topology matches DCD atom selection).
  - Calculates several trajectory summaries between the first and last frames:
    - **TM-score** (`compute_tm_score_manual`) using manual Kabsch alignment implementation (NOT the `tmscoring` library):
      - Aligns structures using Kabsch algorithm.
      - Computes TM-score with normalized distance metric.
      - Returns score and aligned RMSD.
      - Note: Alternative function `compute_tm_score` using `tmscoring` library exists but is NOT used.
    - **Interface RMSD** (`calculate_interface_rmsd`) across receptor residues within 5 Å of the ligand interface.
    - **Change in radius of gyration** (`calculate_diff_radius_of_gyration`).
    - **Normalized change in ligand↔receptor center-of-mass distance** (`calculate_diff_com_distance`).
    - **Normalized change in ligand↔receptor contact counts**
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
  - Output per complex directopython/mdflow/utils.py`
- `load_md_config(yaml_path)`: Load MD simulation parameters from YAML configuration file.
- `serialize_simulation` / `deserialize_simulation`: Save/load OpenMM `Simulation` state (system/integrator XML + checkpoint) to dict.
- `get_forcefield(solvent)`: Returns AMBER19SB protein + water forcefield (TIP3P or other based on config).
- `simulation_startup(topology, positions, md_config)`: Build `System`, `Integrator` (Langevin with temperature and timestep from config) and `Simulation`, set positions.
  - Temperature default: 298.15 K
  - Timestep default: 2 fs (0.002 ps)
  -Input Data Format and Launching

### Input CSV Requirements
- Required columns:
  - `pdb_path`: Path to PDB file (relative to `--indir` or absolute).
  - `pdb_name`: Name identifier for the complex.
- Optional columns for analysis:
  - `ligand_chains`: JSON array string (e.g., `"[\"A\", \"B\"]"`) specifying ligand chain IDs.
  - `receptor_chains`: JSON array string (e.g., `"[\"C\", \"D\"]"`) specifying receptor chain IDs.
- Additional columns in example CSV:
  - `target_id`: Target protein identifier.
  - `binder`: Binder identifier.
  - All columns are preserved in `NAME.pkl` files throughout the pipeline.

### Example Dataset
- `example/input/input.csv`: Example complexes input with all required columns.
- `example/input/pdbs/`: Directory containing example PDB files.

### Running the Pipeline

**Local execution with Conda:**
```bash
nextflow run main.nf \
  -profile conda \
  --input_csv example/input/input.csv \
  --indir example/input/pdbs/ \
  --outdir example/output/
```

**Local execution with Singularity:**
```bash
nextflow run main.nf \
  -profile singularity \
  --singularity_container /path/to/container.sif \
  --input_csv example/input/input.csv \
  --indir example/input/pdbs/ \
  -Deprecated Postprocessing Utilities
- `deprecated/postprocessing/collect_pickles.py` walks any directory tree of per-complex outputs (for example `example/output/analyzed/complexes/`) and aggregates every `.pkl` dictionary into a single pandas DataFrame.
  - **Note**: This utility is in the deprecated directory and may not be actively maintained.
  - Basic usage:
    ```bash
    python deprecated/postprocessing/collect_pickles.py --input_dir example/output/analyzed/complexes
    ```
    This writes `example/output
  -c conf/kaust.config \
  --singularity_container /path/to/container.sif \
  --input_csv example/input/input.csv \
  --indir example/input/pdbs/ \
  --outdir example/output/
```**Input**: CSV (`params.input_csv`) → chunked parts by `split_input_csv` → **limited to first chunk only via `.take(1)`**.
2. **PDB Staging**: `prepare_pdb_inputs` rewrites CSV paths → `stage_pdb_files` copies PDBs with collision-safe names (`${index}_${basename}`).
3. **System Setup**: `system_setup` → per-complex dirs with minimized solvated `PDB`, `PKL`, `LOG`.
4. **Equilibration**: Consumes setup dirs → writes equilibrated `PDB`, `CHK`, updates `LOG`, copies `PKL`.
   - NVT: 0.5 ps with temperature ramp 10K → 298.15K
   - NPT: 3.5 ps total (7 stages × 0.5 ps) with restraint release
5. **Production**: Consumes equilibrated dirs → writes `DCD` trajectory (heavy atoms only), `CSV` metrics, `CHK`, carries forward `PKL`, updates `LOG`.
   - Duration: 1.0 ps (not 200 ps)
   - Checkpoint loaded immediately after pdb_name']` from the CSV; files named `NAME.ext`.
- Logging is cumulative per complex: setup → equilibration → production → analysis.
- **GPU usage**: Both `equilibration` and `production` processes use `process_gpu` label; actual GPU usage depends on profile and platform detection.
- **Containerization**: Supports Conda, Singularity (with `--nv` for GPU), and Docker.
- Stage modules all emit `complexes/*` directories; publishing to `${params.outdir}/` is coordinated centrally inside `main.nf` using DSL2 `output {}` blocks instead of per-process `publishDir`s.
- **Processing limit**: `SYSTEM_SETUP` currently caps to first 1 split file via `.take(1)` (processing only ONE chunk of the input CSV).
- **MD Configuration**: All simulation parameters come from `conf/md.yaml` (or `conf/md_clean.yaml`) passed via `--md_config` to every Python script.
- **Chain format**: `ligand_chains` and `receptor_chains` must be JSON array strings (e.g., `"[\"A\"]"` or `"[\"B\", \"C\"]"`), not space/comma-separated.
- Python `resources/*.py` in each module implement the compute for that stage, leveraging shared helpers from `python/mdflow/utils.py`.
- `nextflow.config` provides runtime parameters and ensures `${projectDir}/python` is importable via `PYTHONPATH`.
- `conf/base.config` defines resource usage policies consumed by process labels in module `.nf` files.
- `conf/md.yaml` (or `conf/md_clean.yaml`) defines ALL simulation parameters passed to Python scripts.
- The `work/` directory is Nextflow's execution sandbox; final artifacts are published to `${params.outdir}/` through the workflow-level DSL2 `output {}` blocks.
- Module `.nf` files stage resource scripts using `file("${moduleDir}/resources/*.py")` and MD config using `file(params.md_config_file)`.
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
      - Gradually reduexample/input/input.csv` with required columns: `pdb_name`, `pdb_path`, and optionally `ligand_chains`, `receptor_chains` (as JSON array strings).
- Prepare PDB files in a directory (e.g., `example/input/pdbs/`).
- Run on conda profile:
  ```bash
  nextflow run main.nf \
    --input_csv example/input/input.csv \
    --indir example/input/pdbs/ \
    --outdir example/output/ \
    -profile conda
  ```odules/<stage>/` with a `main.nf` process and `resources/*.py`, then include it in `main.nf`.
- Keep per-complex artifact naming consistent (`NAME.ext`) to maintain stage compatibility.
- Update `python/mdflow/utils.py` if forcefields, reporters, or logging conventions change.
- **Update MD configuration**: Modify `conf/md.yaml` to change simulation parameters (times, temperatures, force constants, etc.).
- Validate `params.conda_container`, `params.singularity_container`, or `params.docker_container` to match your environment.
- To process more than one CSV chunk, modify the `.take(1)` limit in `modules/system_setup/main.nf`.
- Rebuild Singularity container using `envs/make_sif.sh` if dependencies in `envs/env.yml` change.
- For troubleshooting, check per-complex `NAME.log` files in output directories for detailed execution logs
    --input_csv example/input/input.csv \
    --indir example/input/pdbs/ \
    --outdir example/output/ \
    --singularity_container /path/to/container.sif \
    -profile singularity
  ```
- For cluster execution, add site-specific config (e.g., `-c conf/kaust.config`).
- Outputs will be under `${params.outdir}/` with subdirectories: `minimized/`, `equilibrated/`, `produced/`, `analyzed/`.
- Nextflow reports will be in `${params.outdir}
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
