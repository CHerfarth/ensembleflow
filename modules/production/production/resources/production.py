#!/usr/bin/env python3
import logging
import os
import traceback
from sys import stdout

import openmm
from ensembleflow import utils
from ensembleflow.filenames import CheckpointType, PDBType, TrajectoryType
from ensembleflow.step import PipelineStep

logger = logging.getLogger(__name__)


def production(system_dir, output_dir, config):
    """Runs production MD. output_dir contains all necessary files
    (copied from equilibration) and receives all production outputs."""

    prod_cfg = config["production"]
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(logger, output_dir)

    try:
        logger.info("========== Starting Production ==========")

        pdb = utils.get_from_pdbfile(system_dir, PDBType.AFTER_NPT)
        prmtop_path = utils.get_prmtop_filepath(system_dir)

        simulation, system, integrator = utils.simulation_startup(
            prmtop_path,
            pdb.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            box_vectors=pdb.topology.getPeriodicBoxVectors(),
        )

        checkpoint_filepath = utils.get_checkpoint_filepath(
            system_dir,
            CheckpointType.AFTER_EQUILIBRATION,
        )
        # positions/box vectors above are just placeholders to satisfy
        # createSystem(nonbondedMethod=PME, ...) - loadCheckpoint overwrites
        # positions, velocities, and box vectors with the real state.
        simulation.loadCheckpoint(checkpoint_filepath)
        logger.info(f"Loaded checkpoint from {checkpoint_filepath}")

        production_time_in_ps = prod_cfg["production_time"]
        write_frequency_in_ps = prod_cfg["trajectory_write_frequency"]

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

        traj_filepath = utils.get_trajectory_filepath(
            output_dir,
            TrajectoryType.PRODUCTION,
        )
        stats_filepath = utils.get_trajectory_stats_filepath(output_dir)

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
                # comment out for now, we neeed to write dcd with water
                enforcePeriodicBox=False,
            ),
        )

        simulation.currentStep = 0
        simulation.step(total_steps)

        checkpoint_filepath = utils.get_checkpoint_filepath(
            output_dir,
            CheckpointType.AFTER_PRODUCTION,
        )
        simulation.saveCheckpoint(checkpoint_filepath)

        logger.info("========== Production Complete ==========")

    except Exception as e:
        name = utils.get_system_data(output_dir)["name"]
        logger.error(f"Failed production for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class Production(PipelineStep):
    def check_required_files(self, system_dir, args):
        return (
            utils.system_data_present(system_dir)
            and utils.pdb_present(system_dir, pdb_type=PDBType.AFTER_NPT)
            and utils.checkpoint_present(
                system_dir,
                checkpoint_type=CheckpointType.AFTER_EQUILIBRATION,
            )
            and utils.prmtop_present(system_dir)
        )

    def setup_output(self, system_dir, output_dir, args):
        os.makedirs(output_dir, exist_ok=True)
        utils.dump_system_data(output_dir, dict(utils.get_system_data(system_dir)))
        utils.copy_prmtop_file(system_dir, output_dir)
        return utils.get_system_data(output_dir)

    def run(self, system_dir, output_dir, config, args):
        production(system_dir, output_dir, config)
        logger.info("Production complete.")


if __name__ == "__main__":
    Production().execute()
