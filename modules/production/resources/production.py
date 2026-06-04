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


def production(system_dir, config):
    """
    """
    prod_cfg = config["production"]
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(logger, system_dir)

    try:
        logger.info("========== Starting Production ==========")

        pdb_file = utils.get_energy_minimized_pdb_filepath(system_dir)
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

        checkpoint_filepath = utils.get_checkpoint_filepath(system_dir) 
        simulation.loadCheckpoint(checkpoint_filepath)
        logger.info(f"Loaded checkpoint from {checkpoint_filepath}")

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

        logger.info("Starting production MD")

        simulation.reporters.clear()
        simulation.context.reinitialize(preserveState=True)

        dcd_filepath = utils.get_trajectory_filepath(system_dir)
        stats_filepath = utils.get_trajectory_stats_filepath(system_dir)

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
                stats_filepath,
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
                dcd_filepath,
                steps_per_write,
                atomSubset=heavy_atoms,
                enforcePeriodicBox=False,
            ),
        )

        simulation.currentStep = 0
        simulation.step(total_steps)

        simulation.saveCheckpoint(checkpoint_filepath)

        logger.info("========== Production Complete ==========")
        '''# save final frame as PDB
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
        logger.info("Saved dry final frame PDB")        '''

        logger.info(f"Completed MD for: {name}")
        logger.info(f"========== Production Complete: {name} ==========")

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed production for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )

    parser.add_argument(
        "--system_dir",
        help="Directory containing all necessary system files",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Output directory",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    utils.copy_system_files(
        args.system_dir,
        args.output_dir,
    )

    if (
        not utils.log_file_present(args.system_dir)
        or not utils.system_data_present(args.system_dir)
        or not utils.energy_minimized_pdb_present(args.system_dir)
        or not utils.checkpoint_present(args.system_dir)
    ):
        logger.warning(
            "Skipping, since missing required files!",
        )
        return

    production(args.output_dir, config)

    logger.info("Production complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()