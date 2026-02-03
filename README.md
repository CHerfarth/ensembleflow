# MDFlow

A Nextflow pipeline for automated molecular dynamics (MD) simulations of protein complexes. MDFlow enables parallel processing of multiple complexes through a modular workflow optimized for high-performance computing clusters with GPU support.

## Quick Start

```bash
# Run with Conda (local)
nextflow run main.nf \
  -profile conda \
  --input_csv example/input/input.csv \
  --indir example/input/pdbs/ \
  --outdir example/output/
```

## Pipeline Overview

MDFlow consists of four sequential modules:

1. **System Setup** — Prepares protein structures, adds solvent, and performs energy minimization
2. **Equilibration** — NVT heating with restraints, followed by NPT equilibration with gradual restraint release
3. **Production** — MD production run with trajectory recording
4. **Analysis** — Calculates structural metrics (radius of gyration, TM-score, interface RMSD, contact changes)

Each complex is processed in parallel, with results and logs written to individual subdirectories.

## Requirements

- **Nextflow** (≥25.10.2)
- **Conda** or **Singularity** (for containerization)
- **GPU** (optional but recommended for equilibration and production stages)
- **Input CSV** with protein complex metadata
- **PDB files** for each complex

## Input Requirements

### CSV Format

Your input CSV must include:

**Required columns:**
- `pdb_path` — Path to PDB file (relative to `--indir` or absolute)
- `pdb_name` — Unique identifier for each complex

**Optional columns (required for analysis):**
- `ligand_chains` — JSON array of ligand chain IDs (e.g., `"[\"A\", \"B\"]"`)
- `receptor_chains` — JSON array of receptor chain IDs (e.g., `"[\"C\"]"`)

All columns are preserved throughout the pipeline and stored in output pickle files.

### Example CSV

See `example/input/input.csv` for a complete example with all required fields.

## Output Structure

For each complex, the pipeline creates a subdirectory in `--outdir` containing:

- `{complex_name}.log` — Cumulative log from all pipeline stages
- `{complex_name}.pdb` — Final structure
- `{complex_name}.dcd` — MD trajectory (heavy atoms only)
- `{complex_name}.csv` — Time-series metrics (energy, temperature, volume)
- `{complex_name}.pkl` — Metadata dictionary (CSV row + analysis results)
- `{complex_name}.chk` — OpenMM checkpoint file

Results are organized by stage: `minimized/`, `equilibrated/`, `produced/`, `analyzed/`

## Configuration

### Basic Settings (`conf/md.yaml`)

Adjust simulation parameters without modifying code:


### Advanced Customization

Modify Python scripts in `modules/{module_name}/resources/{file}.py` to:
- Change force fields or simulation protocols
- Add custom analysis metrics
- Modify restraint schedules

**Note:** If you add new Python dependencies, update `envs/env.yml` and rebuild the Singularity container.

## Running the Pipeline

### Local Execution (Conda)

Best for testing or small datasets:

```bash
nextflow run main.nf \
  -profile conda \
  --input_csv example/input/input.csv \
  --indir example/input/pdbs/ \
  --outdir example/output/
```

**Note:** First run will be slow while Conda builds the environment.

### Local Execution (Singularity)

First build the container:

```bash
cd envs
bash make_sif.sh
```

Then run:

```bash
nextflow run main.nf \
  -profile singularity \
  --singularity_container envs/env.sif \
  --input_csv example/input/input.csv \
  --indir example/input/pdbs/ \
  --outdir example/output/
```

### Cluster Execution

MDFlow is designed for parallel execution on HPC clusters. Configure your cluster by creating a custom config file (see `conf/kaust.config` as template).

**Example (KAUST Ibex cluster):**

```bash
nextflow run main.nf \
  -profile singularity \
  -c conf/kaust.config \
  --singularity_container /path/to/container.sif \
  --input_csv data/complexes.csv \
  --indir data/pdbs/ \
  --outdir results/
```

### Reanalyzing Existing Results

To rerun only the analysis stage on existing production outputs:

```bash
nextflow run just_analyse.nf \
  -profile conda \
  --analysis_indir results/produced/complexes/ \
  --outdir results/reanalysis/
```

## Parameters

| Parameter | Required | Default | Description |
|-----------|----------|---------|-------------|
| `--input_csv` | Yes | - | Path to input CSV file |
| `--outdir` | Yes | - | Output directory for results |
| `--indir` | No | `example/input` | Directory containing PDB files |
| `--md_config_file` | No | `conf/md.yaml` | MD simulation configuration |
| `--singularity_container` | Conditional* | - | Path to Singularity SIF file |
| `--analysis_indir` | Yes** | - | Input directory for analysis-only workflow |

*Required when using `-profile singularity`  
**Only for `just_analyse.nf` workflow

## Module Details

### System Setup
- Splits input CSV for parallel processing
- Stages PDB files with collision-safe naming
- Fixes missing residues/atoms using PDBFixer
- Relaxes structures with PyRosetta FastRelax
- Adds solvent and performs energy minimization

### Equilibration
- **NVT phase**: Heats from 10K → 298.15K with position restraints (0.5 ps)
- **NPT phase**: 7 stages with gradual restraint release (3.5 ps total)
- GPU-accelerated for performance
- Saves checkpoint for production continuation

### Production
- Loads equilibration checkpoint
- Runs unrestrained MD at target temperature/pressure
- Records heavy-atom trajectory to DCD format
- Logs energy and system properties to CSV
- GPU-accelerated for performance

### Analysis
- Computes TM-score (manual Kabsch alignment)
- Calculates interface RMSD (5 Å cutoff)
- Measures radius of gyration changes
- Tracks center-of-mass distance
- Counts ligand-receptor contacts

## Performance Notes

- **Parallel scaling**: Each complex runs independently; scales with available CPUs/GPUs
- **Local execution**: Suitable for testing or <10 complexes
- **Cluster execution**: Recommended for production workloads; supports hundreds of simultaneous simulations
- **GPU acceleration**: Equilibration and production stages benefit significantly from CUDA-enabled GPUs

## Troubleshooting

**Complex skipped during processing:**  
Check the complex's `.log` file for errors. Common issues: missing PDB file, malformed chain IDs, energy explostion during equilibration/production or missing required files from previous stages.

**Out of memory errors:**  
Adjust process resources in `conf/base.config` or your cluster config file.

## Citation

Work in progress. Full citation list for dependencies (OpenMM, PyRosetta, MDAnalysis, etc.) coming soon.

## License

[To be added]
