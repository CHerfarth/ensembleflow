#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import subprocess
import sys
import tempfile
import traceback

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


AMBERTOOLS_BIN = (
    "/opt/ambertools/bin"  # bind-mounted from IBEX into the Singularity container
)


def _ambertools_cmd(name):
    """Return path to an AmberTools binary, preferring the bind-mounted location."""
    import shutil

    bound = os.path.join(AMBERTOOLS_BIN, name)
    if os.path.isfile(bound):
        return bound
    return shutil.which(name)


def assign_protonation_states(pdb_path, pH, logger):
    """
    Runs PROPKA on a heavy-atom PDB and returns a dict mapping
    (chain_id, res_num) -> variant_name for non-default protonation states.

    HIS is omitted — pdb4amber calls reduce internally, and reduce assigns
    HIE/HID/HIP tautomers from H-bond geometry (more reliable than pKa for HIS).

    Residues handled:
      ASP : ASH (protonated, neutral)  if pKa > pH
      GLU : GLH (protonated, neutral)  if pKa > pH
      LYS : LYN (deprotonated, neutral) if pKa < pH
      CYS : CYX (deprotonated)         if pKa < pH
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
            pass  # owned by reduce via pdb4amber --reduce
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
            logger.info(
                f"  PROPKA: {res_name} {chain}{res_id} pKa={pka:.2f} → {variant}",
            )

    logger.info(f"PROPKA assigned {len(variants)} non-default protonation states")
    return variants


def apply_propka_renaming(pdb_text, propka_variants, logger):
    """
    Rewrites residue names in ATOM/HETATM records (columns 17-20) according to
    propka_variants: {(chain_id, res_num): variant_name}.

    This must happen before pdb4amber so that pdb4amber's internal reduce call
    sees the correct protonation-state residue names when it optimizes H-bond
    networks and adds H. Only ASP/GLU/LYS/CYS are renamed here; HIS is left
    as-is for reduce to decide (HIE/HID/HIP).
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
                new_name = propka_variants[key]
                old_name = line[17:20].strip()
                line = line[:17] + f"{new_name:<3s}" + line[20:]
                if old_name != new_name:
                    logger.debug(
                        f"  renamed {old_name} → {new_name} at chain {chain_id} res {res_num}",
                    )
        out_lines.append(line)
    return "".join(out_lines)


def run_pdb4amber(input_path, output_path, logger):
    """
    Runs pdb4amber --reduce on a heavy-atom PDB.

    pdb4amber --reduce calls reduce internally, which:
      - Optimizes the H-bond network (ASN/GLN heavy-atom flips)
      - Assigns HIS tautomers (HIE/HID/HIP residue names) from geometry
      - Adds H to the structure

    pdb4amber then converts all atom names to AMBER19 standard so that
    tleap (and downstream OpenMM AMBER19 forcefield) can recognize every atom.

    The PROPKA residue renaming (ASH/GLH/LYN/CYX) applied upstream is
    preserved: pdb4amber passes these residue names through to its output
    and tleap uses the corresponding AMBER templates for H placement.

    If pdb4amber is not found, copies input unchanged with a warning.
    """
    pdb4amber_bin = _ambertools_cmd("pdb4amber")
    if pdb4amber_bin is None:
        logger.warning(
            "pdb4amber not found — skipping AMBER name conversion and reduce optimization",
        )
        import shutil

        shutil.copy2(input_path, output_path)
        return

    logger.info(f"Using pdb4amber at: {pdb4amber_bin}")
    result = subprocess.run(
        [pdb4amber_bin, "-i", input_path, "-o", output_path, "--reduce", "--no-conect"],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        logger.warning(f"pdb4amber exited {result.returncode}: {result.stderr.strip()}")
    if result.stdout.strip():
        logger.info(f"pdb4amber output:\n{result.stdout.strip()}")
    if result.stderr.strip():
        logger.info(f"pdb4amber stderr:\n{result.stderr.strip()}")

    # Log HIS tautomer assignments from pdb4amber/reduce output for auditing
    if os.path.exists(output_path):
        his_seen = {}
        with open(output_path) as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")) and len(line) >= 26:
                    res_name = line[17:20].strip()
                    if res_name in ("HIE", "HID", "HIP"):
                        chain_id = line[21]
                        res_num = int(line[22:26].strip())
                        his_seen[(chain_id, res_num)] = res_name
        for key, tautomer in his_seen.items():
            logger.info(
                f"  pdb4amber/reduce HIS tautomer: chain {key[0]} res {key[1]} → {tautomer}",
            )
        logger.info(f"pdb4amber/reduce assigned {len(his_seen)} HIS tautomers")

    logger.info("pdb4amber complete")


_FF19SB_LEAPRC = "leaprc.protein.ff19SB"
_WATER_LEAPRC = {
    "tip3p": "leaprc.water.tip3p",
    "tip4pew": "leaprc.water.tip4pew",
    "spce": "leaprc.water.spce",
}


def run_tleap(input_path, output_path, water_model, logger):
    """
    Runs tleap to validate and finalize the pdb4amber output.

    tleap sources ff19SB and the water leaprc, loads the pdb4amber PDB
    (which already has AMBER-standard H atoms and residue names), and saves
    a clean PDB. This catches any remaining topology issues (missing atoms,
    non-standard connectivity) before OpenMM solvation and minimization.

    Solvation is intentionally NOT done here; OpenMM addSolvent handles it
    so that ionic strength is set accurately from config.

    If tleap is not found, copies input unchanged with a warning.
    """
    tleap_bin = _ambertools_cmd("tleap")
    if tleap_bin is None:
        logger.warning(
            "tleap not found — skipping tleap validation (topology errors may surface at minimize)",
        )
        import shutil

        shutil.copy2(input_path, output_path)
        return

    water_leaprc = _WATER_LEAPRC.get(water_model, "leaprc.water.tip3p")

    with tempfile.NamedTemporaryFile(delete=False, suffix=".in", mode="w") as script_f:
        script_path = script_f.name
        script_f.write(
            f"source {_FF19SB_LEAPRC}\n"
            f"source {water_leaprc}\n"
            f"mol = loadpdb {input_path}\n"
            f"savepdb mol {output_path}\n"
            "quit\n",
        )

    logger.info(f"Using tleap at: {tleap_bin}")
    result = subprocess.run(
        [tleap_bin, "-f", script_path],
        capture_output=True,
        text=True,
        check=False,
    )

    try:
        os.remove(script_path)
    except Exception:
        pass

    if result.returncode != 0:
        logger.warning(f"tleap exited {result.returncode}: {result.stderr.strip()}")
    if result.stdout.strip():
        logger.info(f"tleap output:\n{result.stdout.strip()}")
    logger.info("tleap validation complete")


def process_pdb_row(row, output_dir, config):
    """
    Processes a single row from the CSV.

    Pipeline:
      1. PDBFixer       — fix missing residues/atoms (heavy atoms)
      2. FastRelax      — relax heavy-atom structure (PyRosetta)
      3. PROPKA         — predict pKa; rename ASP/GLU/LYS/CYS residues upstream
                          so pdb4amber's internal reduce sees the correct names
      4. pdb4amber      — calls reduce internally (--reduce flag):
                            · ASN/GLN heavy-atom flips from H-bond geometry
                            · HIE/HID/HIP assignment for HIS
                            · H addition with AMBER19-standard atom names
      5. tleap          — load ff19SB + water leaprc; validate and save clean PDB
      6. addSolvent     — OpenMM solvation + ions (ionic strength from config)
      7. minimize       — OpenMM energy minimization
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
                logger.info(
                    f"  PDBFixer missing residues: chain {chain_id} insert at pos {res_idx}: {residues}",
                )
        else:
            logger.info("  PDBFixer: no missing residues")

        fixer.findNonstandardResidues()
        if fixer.nonstandardResidues:
            for res, std_name in fixer.nonstandardResidues:
                logger.info(
                    f"  PDBFixer nonstandard residue: {res.name} {res.id} chain {res.chain.id} → replaced with {std_name}",
                )
        else:
            logger.info("  PDBFixer: no nonstandard residues")
        fixer.replaceNonstandardResidues()

        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            for res, atoms in fixer.missingAtoms.items():
                logger.info(
                    f"  PDBFixer missing atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}",
                )
        else:
            logger.info("  PDBFixer: no missing heavy atoms")
        if fixer.missingTerminals:
            for res, atoms in fixer.missingTerminals.items():
                logger.info(
                    f"  PDBFixer missing terminal atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}",
                )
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
            tempfile.NamedTemporaryFile(
                delete=False,
                suffix=".pdb",
            ) as relaxed_pdb_file,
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

        # --- 3_propka: predict pKa from relaxed structure and rename residues ---
        # PROPKA runs on the heavy-atom relaxed structure so pKa values reflect
        # the final conformation. Non-default protonation states are encoded as
        # residue name changes (ASH/GLH/LYN/CYX) directly in the PDB text so
        # that pdb4amber's internal reduce call (step 4) sees them and tleap
        # (step 5) uses the matching AMBER forcefield templates for H placement.
        target_pH = setup_cfg.get("protonation_pH", 7.4)
        logger.info(f"Running PROPKA at pH {target_pH}...")
        with tempfile.NamedTemporaryFile(
            delete=False,
            suffix=".pdb",
            mode="w",
        ) as propka_in_file:
            propka_in_path = propka_in_file.name
        PDBFile.writeFile(relaxed_pdb.topology, relaxed_pdb.positions, propka_in_path)
        protonation_variants = assign_protonation_states(
            propka_in_path,
            target_pH,
            logger,
        )
        try:
            os.remove(propka_in_path)
        except Exception:
            pass

        with open(relaxed_pdb_path) as f:
            relaxed_pdb_text = f.read()
        propka_renamed_text = apply_propka_renaming(
            relaxed_pdb_text,
            protonation_variants,
            logger,
        )
        with tempfile.NamedTemporaryFile(
            delete=False,
            suffix=".pdb",
            mode="w",
        ) as propka_renamed_file:
            propka_renamed_path = propka_renamed_file.name
            propka_renamed_file.write(propka_renamed_text)

        try:
            os.remove(relaxed_pdb_path)
        except Exception:
            pass

        # --- 4_pdb4amber: H-bond network optimization + H addition (AMBER naming) ---
        # pdb4amber --reduce calls reduce internally on the PROPKA-renamed PDB:
        #   · reduce sees ASH/GLH/LYN/CYX residue names from step 3 and HIS
        #   · reduce optimizes ASN/GLN heavy-atom positions and assigns HIE/HID/HIP
        #   · pdb4amber converts all atom names to AMBER19 standard
        # Output: H-containing PDB with AMBER19-standard names throughout.
        logger.info(
            "Running pdb4amber --reduce (H-bond network optimization + AMBER19 H addition)...",
        )
        with tempfile.NamedTemporaryFile(
            delete=False,
            suffix=".pdb",
        ) as pdb4amber_out_file:
            pdb4amber_out_path = pdb4amber_out_file.name
        run_pdb4amber(propka_renamed_path, pdb4amber_out_path, logger)

        try:
            os.remove(propka_renamed_path)
        except Exception:
            pass

        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.REDUCED,
            topology=PDBFile(pdb4amber_out_path).topology,
            positions=PDBFile(pdb4amber_out_path).positions,
        )

        # --- 5_tleap: validate topology and finalize AMBER-ready PDB ---
        # tleap loads ff19SB + water leaprc, reads the pdb4amber output
        # (already H-containing with AMBER19 names), and writes a clean PDB.
        # This catches residual topology issues before OpenMM solvation.
        logger.info("Running tleap for topology validation and PDB finalization...")
        with tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as tleap_out_file:
            tleap_out_path = tleap_out_file.name
        run_tleap(pdb4amber_out_path, tleap_out_path, setup_cfg["water_model"], logger)

        try:
            os.remove(pdb4amber_out_path)
        except Exception:
            pass

        amber_pdb = PDBFile(tleap_out_path)
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.WITH_HYDROGENS,
            topology=amber_pdb.topology,
            positions=amber_pdb.positions,
        )

        try:
            os.remove(tleap_out_path)
        except Exception:
            pass

        # --- 6_solvation: add water box + ions (OpenMM) ---
        # H are already placed by pdb4amber/reduce. OpenMM handles solvation
        # so that box size, water count, and ionic strength are computed
        # automatically from the config padding and ionic_strength values.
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

        # --- Store data from input CSV ---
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
