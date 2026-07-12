#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import sys
import tempfile
import traceback

import subprocess

import openmm
import pdbfixer
import propka.run
import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import CheckpointType, PDBType
from openmm.app import Modeller, PDBFile
from pyrosetta.rosetta.core.kinematics import MoveMap
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover

logger = logging.getLogger(__name__)

pr.init()


def pr_relax(pdb_file, relaxed_pdb_path, config):
    """
    Relaxes a PDB structure using PyRosetta's FastRelax.
    """
    pose = pr.pose_from_pdb(pdb_file)
    start_pose = pose.clone()
    setup_cfg = config["system_setup"]

    mm = MoveMap()
    mm.set_chi(True)
    mm.set_bb(True)
    mm.set_jump(False)

    fr = FastRelax()
    fr.set_scorefxn(pr.get_fa_scorefxn())
    fr.set_movemap(mm)
    fr.max_iter(setup_cfg["fastrelax_max_iter"])
    fr.min_type(setup_cfg["fastrelax_min_type"])
    fr.constrain_relax_to_start_coords(setup_cfg["fastrelax_constrain_to_start"])
    fr.apply(pose)

    aln = AlignChainMover()
    aln.source_chain(0)
    aln.target_chain(0)
    aln.pose(start_pose)
    aln.apply(pose)

    for resid in range(1, pose.total_residue() + 1):
        if pose.residue(resid).is_protein():
            b = start_pose.pdb_info().bfactor(resid, 1)
            for atom_id in range(1, pose.residue(resid).natoms() + 1):
                pose.pdb_info().bfactor(resid, atom_id, b)

    pose.dump_pdb(relaxed_pdb_path)


AMBERTOOLS_BIN = "/opt/ambertools/bin"  # bind-mounted from IBEX into the Singularity container


def _ambertools_cmd(name):
    """Return path to an AmberTools binary, preferring the bind-mounted location."""
    import shutil
    bound = os.path.join(AMBERTOOLS_BIN, name)
    if os.path.isfile(bound):
        return bound
    found = shutil.which(name)
    return found


def run_reduce(input_pdb_path, output_pdb_path, logger):
    """
    Runs reduce -build to optimize the H-bond network and add hydrogens.
    Keeps reduce's H in place — these are passed downstream to pdb4amber.

    reduce renames HIS → HIE/HID/HIP and flips ASN/GLN heavy atoms where
    beneficial. Both decisions are preserved in the output file.

    If reduce is not found, logs a warning and copies input unchanged.
    """
    reduce_bin = _ambertools_cmd("reduce")
    if reduce_bin is None:
        logger.warning("reduce not found — skipping H-bond network optimization")
        import shutil
        shutil.copy2(input_pdb_path, output_pdb_path)
        return

    logger.info(f"Using reduce at: {reduce_bin}")
    result = subprocess.run(
        [reduce_bin, "-build", "-Quiet", input_pdb_path],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode not in (0, 1):  # reduce exits 1 on warnings
        logger.warning(f"reduce exited {result.returncode}: {result.stderr.strip()}")

    # Log HIS tautomers for auditing
    his_tautomers = {}
    for line in result.stdout.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            res_name = line[17:20].strip()
            if res_name in ("HIE", "HID", "HIP"):
                chain_id = line[21]
                res_num = int(line[22:26].strip())
                his_tautomers[(chain_id, res_num)] = res_name
    for key, tautomer in his_tautomers.items():
        logger.info(f"  reduce HIS tautomer: chain {key[0]} res {key[1]} → {tautomer}")
    logger.info(f"reduce assigned {len(his_tautomers)} HIS tautomers; keeping reduce's H atoms")

    with open(output_pdb_path, "w") as f:
        f.write(result.stdout)
    logger.info("reduce H-bond network optimization complete")


def assign_protonation_states(pdb_path, pH, logger):
    """
    Runs PROPKA on the structure and returns a dict mapping
    (chain_id, res_num) -> variant_name for non-default protonation states.

    HIS is skipped — reduce's geometric decision (HIE/HID/HIP residue names)
    takes ownership of histidine tautomers.

    Titratable residues handled:
      ASP : ASH (protonated, neutral) if pKa > pH
      GLU : GLH (protonated, neutral) if pKa > pH
      LYS : LYN (deprotonated, neutral) if pKa < pH
      CYS : CYX (deprotonated) if pKa < pH
    """
    mol = propka.run.single(pdb_path, optargs=["--quiet"])
    conformations = mol.conformations
    conformation = conformations.get("", next(iter(conformations.values())))

    variants = {}

    for group in conformation.groups:
        if not hasattr(group, "pka_value") or group.pka_value is None:
            continue

        chain = group.atom.chain_id
        res_id = group.atom.res_num
        res_name = group.residue_type
        pka = group.pka_value

        protonated = pka > pH

        variant = None
        if res_name == "HIS":
            pass  # HIS tautomers owned by reduce (HIE/HID/HIP residue names already in file)
        elif res_name == "ASP" and protonated:
            variant = "ASH"
        elif res_name == "GLU" and protonated:
            variant = "GLH"
        elif res_name == "LYS" and not protonated:
            variant = "LYN"
        elif res_name == "CYS" and not protonated:
            variant = "CYX"

        if variant is not None:
            variants[(chain, res_id)] = variant
            logger.info(f"  PROPKA: {res_name} {chain}{res_id} pKa={pka:.2f} → {variant}")

    logger.info(f"PROPKA assigned {len(variants)} non-default protonation states")
    return variants


# PROPKA variant name → residue name to write into ATOM records
_PROPKA_TO_RESNAME = {
    "ASH": "ASH",
    "GLH": "GLH",
    "LYN": "LYN",
    "CYX": "CYX",
}


def apply_propka_renaming(pdb_text, propka_variants, logger):
    """
    Rewrites residue names in ATOM/HETATM records (columns 17-20) according to
    propka_variants: {(chain_id, res_num): variant_name}.

    reduce's HIE/HID/HIP names are already in the file and are left untouched.
    Only ASP→ASH, GLU→GLH, LYS→LYN, CYS→CYX substitutions are applied here.
    """
    if not propka_variants:
        return pdb_text

    out_lines = []
    for line in pdb_text.splitlines(keepends=True):
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 26:
            chain_id = line[21]
            try:
                res_num = int(line[22:26].strip())
            except ValueError:
                out_lines.append(line)
                continue
            key = (chain_id, res_num)
            if key in propka_variants:
                new_name = _PROPKA_TO_RESNAME.get(propka_variants[key], propka_variants[key])
                old_name = line[17:20]
                line = line[:17] + f"{new_name:<3s}" + line[20:]
                if old_name.strip() != new_name:
                    logger.debug(f"  renamed {old_name.strip()} → {new_name} at {key}")
        out_lines.append(line)
    return "".join(out_lines)


def run_pdb4amber(input_path, output_path, logger):
    """
    Runs pdb4amber to convert reduce's H-atom naming to AMBER19-compatible names.
    pdb4amber also strips non-standard records and prepares the file for OpenMM's
    AMBER19 forcefield templates.

    If pdb4amber is not found, copies input unchanged with a warning.
    """
    pdb4amber_bin = _ambertools_cmd("pdb4amber")
    if pdb4amber_bin is None:
        logger.warning("pdb4amber not found — skipping AMBER name conversion (H names may be incompatible)")
        import shutil
        shutil.copy2(input_path, output_path)
        return

    logger.info(f"Using pdb4amber at: {pdb4amber_bin}")
    result = subprocess.run(
        [pdb4amber_bin, "-i", input_path, "-o", output_path, "--nohyd", "--no-conect"],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        logger.warning(f"pdb4amber exited {result.returncode}: {result.stderr.strip()}")
    if result.stdout.strip():
        logger.info(f"pdb4amber stdout: {result.stdout.strip()}")
    if result.stderr.strip():
        logger.info(f"pdb4amber stderr: {result.stderr.strip()}")
    logger.info("pdb4amber AMBER name conversion complete")


def process_pdb_row(row, output_dir, config):
    """
    Processes a single row from the CSV.
    """
    name = row["name"]
    pdb_path = row["pdb_path"]
    setup_cfg = config["system_setup"]
    shared_cfg = config["shared"]

    os.makedirs(output_dir, exist_ok=True)

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        logger.info(f"========== Starting Processing: {name} ==========")
        logger.info(f"Input PDB: {pdb_path}")
        logger.info(f"Output Directory: {output_dir}")

        # --- 1_pdbfixer: fix missing residues/atoms ---
        fixer = pdbfixer.PDBFixer(filename=pdb_path)
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.ORIGINAL,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        logger.info("Finding and fixing missing residues/atoms...")
        fixer.findMissingResidues()
        if fixer.missingResidues:
            for (chain_idx, res_idx), residues in fixer.missingResidues.items():
                chain_id = list(fixer.topology.chains())[chain_idx].id
                logger.info(f"  PDBFixer missing residues: chain {chain_id} insert at pos {res_idx}: {residues}")
        else:
            logger.info("  PDBFixer: no missing residues")

        fixer.findNonstandardResidues()
        if fixer.nonstandardResidues:
            for res, std_name in fixer.nonstandardResidues:
                logger.info(f"  PDBFixer nonstandard residue: {res.name} {res.id} chain {res.chain.id} → replaced with {std_name}")
        else:
            logger.info("  PDBFixer: no nonstandard residues")
        fixer.replaceNonstandardResidues()

        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            for res, atoms in fixer.missingAtoms.items():
                logger.info(f"  PDBFixer missing atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}")
        else:
            logger.info("  PDBFixer: no missing heavy atoms")
        if fixer.missingTerminals:
            for res, atoms in fixer.missingTerminals.items():
                logger.info(f"  PDBFixer missing terminal atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}")
        fixer.addMissingAtoms()
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.FIXED,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        # --- 2_fastrelax: PyRosetta relaxation on heavy atoms ---
        with (
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as temp_pdb,
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as relaxed_pdb_file,
        ):
            fixed_for_relax_path = temp_pdb.name
            relaxed_pdb_path = relaxed_pdb_file.name

        logger.info("Writing PDBFixer output for PyRosetta...")
        PDBFile.writeFile(fixer.topology, fixer.positions, fixed_for_relax_path)

        logger.info("Running PyRosetta FastRelax...")
        pr_relax(fixed_for_relax_path, relaxed_pdb_path, config)

        relaxed_pdb = PDBFile(relaxed_pdb_path)
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.RELAXED,
            topology=relaxed_pdb.topology,
            positions=relaxed_pdb.positions,
        )

        try:
            os.remove(fixed_for_relax_path)
        except Exception as e:
            logger.warning(f"Temporary file removal failed: {e}")

        # --- 3_reduce: H-bond network optimization + H addition ---
        # reduce -build adds H, optimizes ASN/GLN flips (heavy atoms) and HIS tautomers
        # (HIE/HID/HIP residue names). All of this is preserved in the output file.
        logger.info("Running reduce for H-bond network optimization and H addition...")
        with (
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb", mode="w") as pre_reduce_file,
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as post_reduce_file,
        ):
            pre_reduce_path = pre_reduce_file.name
            post_reduce_path = post_reduce_file.name
        PDBFile.writeFile(relaxed_pdb.topology, relaxed_pdb.positions, pre_reduce_path)
        run_reduce(pre_reduce_path, post_reduce_path, logger)

        try:
            os.remove(pre_reduce_path)
            os.remove(relaxed_pdb_path)
        except Exception:
            pass

        # --- 4_propka: predict pKa from relaxed heavy-atom structure ---
        # PROPKA is run on the relaxed heavy-atom structure (before reduce's H
        # are added) so that pKa predictions are based on the final coordinates.
        # We apply the renaming to reduce's H-containing output.
        target_pH = setup_cfg.get("protonation_pH", 7.4)
        logger.info(f"Running PROPKA at pH {target_pH} (on relaxed heavy-atom structure)...")
        with tempfile.NamedTemporaryFile(delete=False, suffix=".pdb", mode="w") as propka_in_file:
            propka_in_path = propka_in_file.name
        PDBFile.writeFile(relaxed_pdb.topology, relaxed_pdb.positions, propka_in_path)
        protonation_variants = assign_protonation_states(propka_in_path, target_pH, logger)
        try:
            os.remove(propka_in_path)
        except Exception:
            pass

        # Apply PROPKA renaming to reduce's H-containing PDB (text-level rename of cols 17-20)
        with open(post_reduce_path) as f:
            reduce_pdb_text = f.read()
        renamed_pdb_text = apply_propka_renaming(reduce_pdb_text, protonation_variants, logger)
        with tempfile.NamedTemporaryFile(delete=False, suffix=".pdb", mode="w") as propka_renamed_file:
            propka_renamed_path = propka_renamed_file.name
            propka_renamed_file.write(renamed_pdb_text)

        try:
            os.remove(post_reduce_path)
        except Exception:
            pass

        # --- 5_pdb4amber: convert reduce H-atom names to AMBER19 naming ---
        # pdb4amber standardizes H names so OpenMM's AMBER19 forcefield templates
        # can recognize every atom. Without this step, reduce's naming conventions
        # differ from what AMBER19 expects and parameter lookup fails.
        logger.info("Running pdb4amber to convert H-atom names to AMBER19 convention...")
        with tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as amber_ready_file:
            amber_ready_path = amber_ready_file.name
        run_pdb4amber(propka_renamed_path, amber_ready_path, logger)

        try:
            os.remove(propka_renamed_path)
        except Exception:
            pass

        # Load pdb4amber output — this is the H-containing, AMBER19-ready structure
        amber_pdb = PDBFile(amber_ready_path)
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.WITH_HYDROGENS,
            topology=amber_pdb.topology,
            positions=amber_pdb.positions,
        )

        try:
            os.remove(amber_ready_path)
        except Exception:
            pass

        # --- 6_solvation: add solvent only (H already placed by reduce/pdb4amber) ---
        modeller = Modeller(amber_pdb.topology, amber_pdb.positions)
        forcefield = utils.get_forcefield()

        logger.info("Adding solvent (OpenMM)...")
        modeller.addSolvent(
            forcefield,
            model=setup_cfg["water_model"],
            padding=setup_cfg["solvation_padding"] * openmm.unit.angstrom,
            ionicStrength=setup_cfg["ionic_strength"] * openmm.unit.molar,
        )
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.WITH_SOLVENT,
            topology=modeller.topology,
            positions=modeller.positions,
        )
        utils.log_coordinate_stats(modeller.positions, "post-solvation", logger)
        utils.log_coordinate_stats_prot(
            modeller.positions,
            modeller.topology,
            "post-solvation- protein centroid",
            logger,
        )

        # --- 7_minimization: energy minimization ---
        simulation, system, integrator = utils.simulation_startup(
            modeller.topology,
            modeller.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            forcefield_files=shared_cfg["forcefield_files"],
        )

        platform = simulation.context.getPlatform()

        logger.info(f"OpenMM platform: {platform.getName()}")
        logger.info("Minimizing energy...")

        energy_initial = simulation.context.getState(
            getEnergy=True,
        ).getPotentialEnergy()
        logger.info(f"Initial energy: {energy_initial}")

        simulation.minimizeEnergy(maxIterations=setup_cfg["minimization_steps"])

        energy_final = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        logger.info(f"Minimized energy: {energy_final}")

        positions = simulation.context.getState(getPositions=True).getPositions()

        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.ENERGY_MINIMIZED,
            topology=simulation.topology,
            positions=positions,
        )
        utils.log_coordinate_stats(positions, "post-minimization", logger)

        # --- Store data written in input CSV ---
        system_data = {}
        for key in row:
            system_data[key] = row[key]
        if "ligand_chains" in system_data:
            system_data["ligand_chains"] = utils.parse_chain_field(
                system_data["ligand_chains"],
                "ligand_chains",
            )
        if "receptor_chains" in system_data:
            system_data["receptor_chains"] = utils.parse_chain_field(
                system_data["receptor_chains"],
                "receptor_chains",
            )
        utils.dump_system_data(system_dir=output_dir, system_data=system_data)

        checkpoint_filepath = utils.get_checkpoint_filepath(
            output_dir,
            CheckpointType.AFTER_ENERGY_MINIMIZATION,
        )
        simulation.saveCheckpoint(checkpoint_filepath)
        logger.info("Saved minimization checkpoint")

        logger.info(f"========== Completed: {name} ==========")

    except Exception as e:
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)
        return output_dir


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )
    parser.add_argument("--csv_file", help="Path to the input CSV file.", required=True)
    parser.add_argument(
        "--output_dir",
        help="Directory to save preprocessed PDBs and their data",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    parser.add_argument(
        "--name_output",
        help=(
            "Name of the env var for the last system in the csv. The name is "
            "written to '<name_env>' so the calling shell can export it."
        ),
        default="SYSTEM_NAME",
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.csv_file):
        logger.error("Input CSV file not found: %s", args.csv_file)

    os.makedirs(args.output_dir, exist_ok=True)

    with open(args.csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            process_pdb_row(row, args.output_dir, config)
            system_data = utils.get_system_data(system_dir=args.output_dir)
            with open(f"{args.name_output}", "w") as name_file:
                name_file.write(system_data["name"])

    logger.info("All rows processed.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()