#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback
from sys import stdout

import openmm
from mdflow import utils
from openmm.app import PDBFile
from openmm.app import Modeller
logger = logging.getLogger(__name__)


def production(name, input_dir, output_base_dir, config):
    # --- Directory structure (no subfolders: single continuous run) ---
    output_dir = os.path.join(output_base_dir, name)
    os.makedirs(output_dir, exist_ok=True)

    output_log_path = os.path.join(output_dir, f"{name}.log")
    file_handler = utils.add_complex_specific_logger(logger, name, output_log_path)

    prod_cfg = config["production"]
    shared_cfg = config["shared"]

    try:
        logger.info(f"========== Starting Production: {name} ==========")

        pdb_file = os.path.join(input_dir, name + ".pdb")
        pdb = PDBFile(pdb_file)

        simulation, system, integrator = utils.simulation_startup(
            pdb.topology,
            pdb.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            forcefield_files=shared_cfg["forcefield_files"],
        )

        checkpoint_path = os.path.join(input_dir, name + ".chk")
        simulation.loadCheckpoint(checkpoint_path)
        logger.info(f"Loaded checkpoint from {checkpoint_path}")

        production_time_in_ps = prod_cfg["production_time"]
        write_frequency_in_ps = prod_cfg["trajectory_write_frequency"]

        heavy_atoms = [
            atom.index
            for atom in pdb.topology.atoms()
            if atom.element is not None
            and atom.element.symbol != "H"
            and atom.residue.name not in ("HOH", "WAT")
        ]

        total_steps = int(
            production_time_in_ps
            * openmm.unit.picosecond
            / simulation.integrator.getStepSize(),
        )
        steps_per_write = int(
            write_frequency_in_ps
            * openmm.unit.picosecond
            / simulation.integrator.getStepSize(),
        )

        logger.info(f"Starting production MD for: {name}")
        simulation.reporters.clear()
        simulation.context.reinitialize(preserveState=True)

        # Output files all at top level of output_dir
        dcd_path = os.path.join(output_dir, "8_p_" + name + ".dcd")
        csv_path = os.path.join(output_dir, name + ".csv")

        simulation.reporters.append(
            openmm.app.StateDataReporter(
                stdout,
                steps_per_write,
                step=True,
                potentialEnergy=True,
                temperature=True,
                progress=True,
                remainingTime=True,
                speed=True,
                totalSteps=total_steps,
                separator="\t",
            ),
        )
        simulation.reporters.append( #same as above but with more data and written to a CSV file
            openmm.app.StateDataReporter(
                csv_path,
                steps_per_write,
                step=True,
                potentialEnergy=True,
                kineticEnergy=True,
                totalEnergy=True,
                temperature=True,
                progress=True,
                remainingTime=True,
                speed=True,
                totalSteps=total_steps,
                separator=",",
            ),
        )
        simulation.reporters.append(
            openmm.app.DCDReporter(
                dcd_path,
                steps_per_write,
                atomSubset=heavy_atoms,
                enforcePeriodicBox=False,
            ),
        )

        simulation.currentStep = 0
        simulation.step(total_steps)

        # save final frame as PDB
        final_positions = simulation.context.getState(getPositions=True).getPositions()
        with open(os.path.join(output_dir, "8_p_" + name + ".pdb"), "w") as f:
            PDBFile.writeFile(simulation.topology, final_positions, f)
        logger.info("Saved final frame PDB")        

        simulation.saveCheckpoint(os.path.join(output_dir, name + ".chk"))


        #THIS IS OPTIONAL, U CAN REMOVE IT TO SAVE COMPUTE AND DISK SPACE, BUT IT CAN BE USEFUL TO HAVE A DRY PDB FOR ANALYSIS AND VISUALIZATION
        # save dry (heavy atoms only) PDB 
        heavy_atom_set = set(heavy_atoms)
        to_delete = [atom for atom in simulation.topology.atoms() if atom.index not in heavy_atom_set]
        modeller = Modeller(simulation.topology, final_positions)
        modeller.delete(to_delete)
        with open(os.path.join(output_dir, "8_p_dry_" + name + ".pdb"), "w") as f:
            PDBFile.writeFile(modeller.topology, modeller.positions, f)
        logger.info("Saved dry final frame PDB")        

        logger.info(f"Completed MD for: {name}")
        logger.info(f"========== Production Complete: {name} ==========")

    except Exception as e:
        logger.error(f"Failed production for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )
    parser.add_argument("--input_dir", help="Directory containing energy minimized PDB files to equilibrate", required=True)
    parser.add_argument("--output_dir", help="Directory to save equilibrated systems", required=True)
    parser.add_argument("--mdconfig", help="Path to the MD configuration YAML file.", required=True)
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    input_dirs = [
        os.path.join(args.input_dir, d)
        for d in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, d))
    ]
    if not input_dirs:
        raise FileNotFoundError(f"No directories found in {args.input_dir}")

    for input_subdir in input_dirs:
        name = os.path.basename(input_subdir)
        if not os.path.exists(os.path.join(input_subdir, f"{name}.log")):
            logger.warning(f"Skipping {name}: Missing log file in {input_subdir}")
            continue
        utils.copy_complex_files(name, input_subdir, os.path.join(args.output_dir, name))
        required_files = [f"{name}.pdb", f"{name}.pkl", f"{name}.chk", f"{name}.log"]
        missing_files = [
            f for f in required_files
            if not os.path.exists(os.path.join(input_subdir, f))
        ]
        found_files = [
            f for f in required_files
            if os.path.exists(os.path.join(input_subdir, f))
        ]
        if missing_files:
            logger.warning(
                f"Skipping {name}: Missing required files in {input_subdir}: {', '.join(missing_files)}"
            )
            logger.info(f"Found files: {', '.join(found_files)}")
            continue
        production(name, input_subdir, args.output_dir, config)

    logger.info("Production complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()