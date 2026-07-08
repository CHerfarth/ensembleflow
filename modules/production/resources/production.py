#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback
from sys import stdout

import openmm
from mdflow import utils
from mdflow.filenames import CheckpointType, PDBType, TrajectoryType


logger = logging.getLogger(__name__)


def production(run_dir, config):
    """Runs production MD. run_dir contains all necessary files
    (copied from equilibration) and receives all production outputs."""

    prod_cfg = config["production"]
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(logger, run_dir)

    try:
        logger.info("========== Starting Production ==========")

        pdb = utils.get_from_pdbfile(run_dir, PDBType.AFTER_NPT)

        simulation, system, integrator = utils.simulation_startup(
            pdb.topology,
            pdb.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            forcefield_files=shared_cfg["forcefield_files"],
        )

        checkpoint_filepath = utils.get_checkpoint_filepath(
            run_dir,
            CheckpointType.AFTER_EQUILIBRATION,
        )
        simulation.loadCheckpoint(checkpoint_filepath)
        logger.info(f"Loaded checkpoint from {checkpoint_filepath}")

        production_time_in_ps = prod_cfg["production_time"]
        write_frequency_in_ps = prod_cfg["trajectory_write_frequency"]

        ### ----- Later: write DCD with heavy atoms only (never exclude hydrogen though!) ----- ###
        # heavy_atoms = [
        #     atom.index
        #     for atom in pdb.topology.atoms()
        #     if atom.element is not None
        #     and atom.element.symbol != "H"
        #     and atom.residue.name not in ("HOH", "WAT")
        # ]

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

        traj_filepath = utils.get_trajectory_filepath(run_dir, TrajectoryType.PRODUCTION)
        stats_filepath = utils.get_trajectory_stats_filepath(run_dir)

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
        simulation.reporters.append(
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
                traj_filepath,
                steps_per_write,
                # atomSubset=heavy_atoms,
                atomSubset=None,  # write all atoms for now
                enforcePeriodicBox=False,
            ),
        )

        simulation.currentStep = 0
        simulation.step(total_steps)

        checkpoint_filepath = utils.get_checkpoint_filepath(run_dir, CheckpointType.AFTER_PRODUCTION)
        simulation.saveCheckpoint(checkpoint_filepath)
        logger.info(f"Saved checkpoint to {checkpoint_filepath}")

        ## ---- optional: write a dry production PDB (final frame) with only heavy atoms ---- ##
        # heavy_atom_set = set(heavy_atoms)
        # final_positions = simulation.context.getState(getPositions=True).getPositions()
        # to_delete = [atom for atom in simulation.topology.atoms() if atom.index not in heavy_atom_set]
        # modeller = openmm.app.Modeller(simulation.topology, final_positions)
        # modeller.delete(to_delete)

        # utils.write_to_pdb_file(
        #     system_dir=run_dir,
        #     pdb_type=PDBType.DRY_PROD,
        #     topology=modeller.topology,
        #     positions=modeller.positions,
        # )


        #save dry pdb 

        final_positions = simulation.context.getState(getPositions=True).getPositions()

        heavy_atom_set = set(heavy_atoms)
        to_delete = [atom for atom in simulation.topology.atoms() if atom.index not in heavy_atom_set]        
        modeller = openmm.app.Modeller(simulation.topology, final_positions)
        modeller.delete(to_delete)        
        

        utils.write_to_pdb_file(
            system_dir=system_dir,
            pdb_type=PDBType.DRY_PROD,
            topology=modeller.topology,
            positions=modeller.positions,
        )

        logger.info("========== Production Complete ==========")

    except Exception as e:
        name = utils.get_system_data(run_dir)["name"]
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
        help="Directory containing all necessary equilibration outputs",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Output directory for production results",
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

    if (
        not utils.system_data_present(args.system_dir)
        or not utils.pdb_present(args.system_dir, pdb_type=PDBType.AFTER_NPT)
        or not utils.checkpoint_present(
            args.system_dir,
            checkpoint_type=CheckpointType.AFTER_EQUILIBRATION,
        )
    ):
        logger.warning(
            "Skipping, since missing required files!",
        )
        return

    system_data = utils.get_system_data(args.system_dir)
    name = system_data["name"]
    traj_index = system_data["traj_index"]
    run_dir = os.path.join(args.output_dir, name, f"{name}_{traj_index}")
    os.makedirs(run_dir, exist_ok=True)
    utils.copy_system_files(args.system_dir, run_dir)
    utils.dump_system_data(run_dir, dict(system_data))

    production(run_dir, config)

    logger.info("Production complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()