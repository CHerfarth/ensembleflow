#!/usr/bin/env python3
import logging
import os
import traceback

from ensembleflow import utils
from ensembleflow.filenames import CheckpointType, PDBType
from ensembleflow.step import PipelineStep
from openmm.app.amberinpcrdfile import AmberInpcrdFile

logger = logging.getLogger(__name__)


def minimize_energy(system_dir, output_dir, config):
    """ """
    shared_cfg = config["shared"]
    setup_cfg = config["system_setup"]

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        prmtop_path = utils.get_prmtop_filepath(system_dir)
        inpcrd = AmberInpcrdFile(utils.get_inpcrd_filepath(system_dir))
        simulation, system, integrator = utils.simulation_startup(
            prmtop_path,
            inpcrd.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            box_vectors=inpcrd.boxVectors,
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
            add_chain_info=True,
            system_dir_with_chain_info=system_dir,
            pdb_with_chain_info_type=PDBType.PDB4AMBER,
            prmtop_path=prmtop_path,
        )

        utils.log_coordinate_stats(positions, "post-minimization", logger)
        checkpoint_filepath = utils.get_checkpoint_filepath(
            output_dir,
            CheckpointType.AFTER_ENERGY_MINIMIZATION,
        )
        simulation.saveCheckpoint(checkpoint_filepath)
        logger.info("Saved minimization checkpoint")

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class MinimizeEnergy(PipelineStep):
    def check_required_files(self, system_dir, args):
        return (
            utils.system_data_present(system_dir)
            and utils.inpcrd_present(system_dir)
            and utils.prmtop_present(system_dir)
        )

    def setup_output(self, system_dir, output_dir, args):
        os.makedirs(output_dir, exist_ok=True)
        system_data = dict(utils.get_system_data(system_dir))
        utils.dump_system_data(output_dir, system_data)
        utils.copy_pdb_files(system_dir, output_dir)
        utils.move_log_file(system_dir, output_dir)
        utils.copy_prmtop_file(system_dir, output_dir)
        return system_data

    def run(self, system_dir, output_dir, config, args):
        minimize_energy(system_dir, output_dir, config)
        logger.info("Energy minimization complete.")


if __name__ == "__main__":
    MinimizeEnergy().execute()
