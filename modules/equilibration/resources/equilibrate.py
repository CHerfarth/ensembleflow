#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback
import shutil

import numpy as np
import openmm
from mdflow import utils
from mdflow.filenames import SYSTEM_DATA, CheckpointType, PDBType, TrajectoryType
from openmm.app import PDBFile, StateDataReporter

logger = logging.getLogger(__name__)


def write_checkpoint(topology, positions, path, label, logger):
    """Helper to write a checkpoint PDB and log it."""
    with open(path, "w") as f:
        PDBFile.writeFile(topology, positions, f)
    logger.info(f"[CHECKPOINT] {label} -> {path}")


# def log_coordinate_stats(positions, topology, label, logger):
#     coords = np.array(
#         [[v.x, v.y, v.z] for v in positions.value_in_unit(openmm.unit.nanometer)],
#     )
#     # only protein atoms for centroid
#     protein_indices = [
#         atom.index
#         for atom in topology.atoms()
#         if atom.residue.name not in ("HOH", "WAT", "NA", "CL")
#         and atom.element is not None
#     ]
#     protein_coords = coords[protein_indices]
#     centroid = protein_coords.mean(axis=0)
#     box = topology.getPeriodicBoxVectors()

#     logger.info(f"[COORDS] {label}")
#     logger.info(f"  protein centroid (nm): {np.round(centroid, 3)}")
#     logger.info(
#         f"  protein coord range (nm): {np.round(protein_coords.min(axis=0), 3)} "
#         f"to {np.round(protein_coords.max(axis=0), 3)}",
#     )
#     logger.info(f"  box vectors (nm): {box}")


def nvt_with_restraints(simulation, system, topology, config, dcd_path=None):
    """
    Performs NVT equilibration with position restraints.
    """
    equil_cfg = config["equilibration"]
    shared_cfg = config["shared"]
    nvt_equil_time_in_ps = equil_cfg["nvt_time"]

    restraint_force = openmm.CustomExternalForce(
        "k*periodicdistance(x, y, z, x0, y0, z0)^2",
    )
    restraint_force.addPerParticleParameter("k")
    restraint_force.addPerParticleParameter("x0")
    restraint_force.addPerParticleParameter("y0")
    restraint_force.addPerParticleParameter("z0")
    system.addForce(restraint_force)

    heavy_atoms = [
        atom.index
        for atom in topology.atoms()
        if atom.element is not None
        and atom.element.symbol != "H"
        and atom.residue.name not in ("HOH", "WAT")
    ]
    logger.info("Number of heavy atoms to restrain: %d", len(heavy_atoms))

    restraint_k_value = (
        equil_cfg["restraint_constant"]
        * openmm.unit.kilojoule_per_mole
        / openmm.unit.nanometer**2
    )

    positions = simulation.context.getState(getPositions=True).getPositions()

    for atom_index in heavy_atoms:
        x = positions[atom_index][0]
        y = positions[atom_index][1]
        z = positions[atom_index][2]
        restraint_force.addParticle(int(atom_index), [restraint_k_value, x, y, z])

    logger.info("Restraint particles added: %d", restraint_force.getNumParticles())

    simulation.context.reinitialize(preserveState=True)

    temperatures = np.linspace(
        equil_cfg["temperature_start"],
        shared_cfg["temperature"],
        num=equil_cfg["heating_stages"],
    )

    step_size = simulation.integrator.getStepSize().value_in_unit(
        openmm.unit.picoseconds,
    )
    total_steps = max(int(nvt_equil_time_in_ps / step_size), 1)

    simulation.reporters.append(
        StateDataReporter(
            sys.stdout,
            equil_cfg["reporter_frequency"],
            step=True,
            potentialEnergy=True,
            temperature=True,
            progress=True,
            remainingTime=True,
            speed=True,
            totalSteps=total_steps * len(temperatures),
            separator="\t",
        ),
    )

    # --- NVT DCD trajectory ---
    if dcd_path:
        simulation.reporters.append(
            openmm.app.DCDReporter(
                dcd_path,
                equil_cfg["reporter_frequency"],
                enforcePeriodicBox=False,
                # atomSubset=heavy_atoms,
            ),
        )
        logger.info(f"NVT trajectory will be written to: {dcd_path}")

    first = True
    for temp in temperatures:
        logger.info("  Heating to %.2f K", temp)
        simulation.integrator.setTemperature(temp * openmm.unit.kelvin)
        if first:
            simulation.context.setVelocitiesToTemperature(temp * openmm.unit.kelvin)
            first = False
        simulation.step(total_steps)

    return (
        positions,
        restraint_force,
        heavy_atoms,
    )


def npt_with_restraints(
    simulation,
    system,
    topology,
    restraint_positions,
    restraint_force,
    config,
    heavy_atoms,
    dcd_path=None,
):
    """
    Performs NPT equilibration with releasing position restraints.
    """
    equil_cfg = config["equilibration"]
    npt_equil_time_in_ps = equil_cfg["npt_time"]

    barostat = openmm.MonteCarloBarostat(
        equil_cfg["pressure"] * openmm.unit.bar,
        equil_cfg["barostat_temperature"] * openmm.unit.kelvin,
    )
    system.addForce(barostat)
    simulation.context.reinitialize(preserveState=True)

    restraint_schedule = equil_cfg["restraint_schedule"]

    step_size = simulation.integrator.getStepSize().value_in_unit(
        openmm.unit.picoseconds,
    )
    total_steps = max(int(npt_equil_time_in_ps / step_size), 1)

    simulation.reporters.clear()
    simulation.currentStep = 0

    simulation.reporters.append(
        StateDataReporter(
            sys.stdout,
            equil_cfg["reporter_frequency"],
            step=True,
            potentialEnergy=True,
            temperature=True,
            progress=True,
            remainingTime=True,
            speed=True,
            totalSteps=total_steps * len(restraint_schedule),
            separator="\t",
        ),
    )

    if dcd_path:
        simulation.reporters.append(
            openmm.app.DCDReporter(
                dcd_path,
                equil_cfg["reporter_frequency"],
                enforcePeriodicBox=False,
                # atomSubset=heavy_atoms,
            ),
        )
        logger.info(f"NPT trajectory will be written to: {dcd_path}")

    for k_value in restraint_schedule:
        logger.info("  Running with restraint k = %s kJ/(mol*nm^2)", k_value)
        for force_index in range(restraint_force.getNumParticles()):
            particle_index = heavy_atoms[force_index]
            x = restraint_positions[particle_index][0]
            y = restraint_positions[particle_index][1]
            z = restraint_positions[particle_index][2]
            restraint_force.setParticleParameters(
                force_index,
                int(particle_index),
                [
                    k_value * openmm.unit.kilojoule_per_mole / openmm.unit.nanometer**2,
                    x,
                    y,
                    z,
                ],
            )
        restraint_force.updateParametersInContext(simulation.context)
        simulation.step(total_steps)

    system.removeForce(system.getNumForces() - 1)


def equilibrate(system_dir, output_dir, config):
    """
    Sets up logging and runs NVT + NPT equilibration.
    Reads inputs from system_dir, writes outputs to output_dir.
    """
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(logger, output_dir)

    try:
        logger.info("========== Starting Equilibration ==========")

        pdb = utils.get_from_pdbfile(system_dir, PDBType.ENERGY_MINIMIZED)
        utils.log_coordinate_stats(
            pdb.positions,
            "Input PDB (pre-equilibration)",
            logger,
        )

        simulation, system, integrator = utils.simulation_startup(
            pdb.topology,
            pdb.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            forcefield_files=shared_cfg["forcefield_files"],
        )
        checkpoint_path = utils.get_checkpoint_filepath(
            system_dir,
            CheckpointType.AFTER_ENERGY_MINIMIZATION,
        )
        simulation.loadCheckpoint(checkpoint_path)
        logger.info(f"Loaded minimization checkpoint from {checkpoint_path}")
        logger.info(
            f"Does the system use PBC? : {system.usesPeriodicBoundaryConditions()}",
        )

        platform = simulation.context.getPlatform()
        logger.info(f"OpenMM is computing on platform: {platform.getName()}")

        positions, restraint_force, heavy_atoms = nvt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            config=config,
            dcd_path=utils.get_trajectory_filepath(output_dir, TrajectoryType.NVT),
        )
        nvt_positions = simulation.context.getState(getPositions=True).getPositions()
        utils.log_coordinate_stats(
            nvt_positions,
            "After NVT equilibration",
            logger,
        )
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.AFTER_NVT,
            topology=simulation.topology,
            positions=nvt_positions,
        )

        npt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            restraint_positions=positions,
            restraint_force=restraint_force,
            config=config,
            heavy_atoms=heavy_atoms,
            dcd_path=utils.get_trajectory_filepath(output_dir, TrajectoryType.NPT),
        )
        npt_positions = simulation.context.getState(getPositions=True).getPositions()
        utils.log_coordinate_stats(
            npt_positions,
            "After NPT equilibration",
            logger,
        )
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.AFTER_NPT,
            topology=simulation.topology,
            positions=npt_positions,
        )

        logger.info("Saving equilibrated system...")
        checkpoint_filepath = utils.get_checkpoint_filepath(
            output_dir,
            CheckpointType.AFTER_EQUILIBRATION,
        )
        simulation.saveCheckpoint(checkpoint_filepath)
        logger.info("========== Equilibration Complete ==========")

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser()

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
    parser.add_argument(
        "--traj_index",
        type=int,
        required=True,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    if (
        not utils.system_data_present(args.system_dir)
        or not utils.pdb_present(
            args.system_dir,
            pdb_type=PDBType.ENERGY_MINIMIZED,
        )
        or not utils.checkpoint_present(
            args.system_dir,
            checkpoint_type=CheckpointType.AFTER_ENERGY_MINIMIZATION,
        )
    ):
        logger.warning("Skipping, since missing required files!")
        return

    os.makedirs(args.output_dir, exist_ok=True)
    traj_data = dict(utils.get_system_data(args.system_dir))
    traj_data["traj_index"] = args.traj_index
    utils.dump_system_data(args.output_dir, traj_data)

    equilibrate(args.system_dir, args.output_dir, config)

    logger.info("Equilibration complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()