#!/usr/bin/env python3
import argparse
import logging
import os
import shutil
import traceback
from sys import stdout

import numpy as np
import openmm
from mdflow import utils
from openmm.app import PDBFile, StateDataReporter

# Initialize module-level logger
logger = logging.getLogger(__name__)


def nvt_with_restraints(
    simulation,
    system,
    topology,
    nvt_equil_time_in_ps,
):
    """
    Performs NVT equilibration with position restraints.
    """
    # define the force (same expression)
    restraint_force = openmm.CustomExternalForce(
        "k*periodicdistance(x, y, z, x0, y0, z0)^2",
    )
    restraint_force.addPerParticleParameter("k")
    restraint_force.addPerParticleParameter("x0")
    restraint_force.addPerParticleParameter("y0")
    restraint_force.addPerParticleParameter("z0")
    system.addForce(restraint_force)

    # Select heavy atoms from the correct topology
    heavy_atoms = [
        atom.index
        for atom in topology.atoms()
        if atom.element is not None
        and atom.element.symbol != "H"
        and atom.residue.name not in ("HOH", "WAT")
    ]
    logger.info("Number of heavy atoms to restrain: %d", len(heavy_atoms))

    # numeric restraint constant (kJ/mol/nm^2)
    restraint_k_value = (
        1000.0 * openmm.unit.kilojoule_per_mole / openmm.unit.nanometer**2
    )

    # positions as Quantity array
    positions = simulation.context.getState(getPositions=True).getPositions()

    # add particles with numeric floats (no Quantity)
    for atom_index in heavy_atoms:
        x = positions[atom_index][0]
        y = positions[atom_index][1]
        z = positions[atom_index][2]
        restraint_force.addParticle(int(atom_index), [restraint_k_value, x, y, z])

    logger.info("Restraint particles added: %d", restraint_force.getNumParticles())

    simulation.context.reinitialize(
        preserveState=True,
    )  # ok here because we added a force to system

    # Temperatures: use a smooth ramp (more steps)
    temperatures = np.linspace(
        10.0,
        298.15,
        num=8,
    )

    # number of steps per stage
    step_size = simulation.integrator.getStepSize().value_in_unit(
        openmm.unit.picoseconds,
    )
    total_steps = int((nvt_equil_time_in_ps) / (step_size))
    total_steps = max(total_steps, 1)

    # --- REPORTERS ---
    # 1. Console Reporter (stdout)
    simulation.reporters.append(
        StateDataReporter(
            stdout,
            500,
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

    # Do not reset velocities every stage; only set them once initially
    first = True
    for temp in temperatures:
        logger.info("  Heating to %.2f K", temp)
        simulation.integrator.setTemperature(temp * openmm.unit.kelvin)
        if first:
            simulation.context.setVelocitiesToTemperature(temp * openmm.unit.kelvin)
            first = False
        # run a block of steps for this temperature
        simulation.step(total_steps)

    # return the stored restraint reference positions and force object
    return positions, restraint_force


def npt_with_restraints(
    simulation,
    system,
    topology,
    restraint_positions,
    restraint_force,
    npt_equil_time_in_ps,
):
    """
    Performs NPT equilibration with releasing position restraints.
    """
    # add barostat
    barostat = openmm.MonteCarloBarostat(
        1 * openmm.unit.bar,
        298.15 * openmm.unit.kelvin,
    )
    system.addForce(barostat)

    # reinitialize context because system changed
    simulation.context.reinitialize(preserveState=True)

    restraint_schedule = [500.0, 250.0, 100.0, 50.0, 10.0, 0.0, 0.0]

    # compute steps
    step_size = simulation.integrator.getStepSize().value_in_unit(
        openmm.unit.picoseconds,
    )
    total_steps = int((npt_equil_time_in_ps * 1.0) / (step_size))
    total_steps = max(total_steps, 1)

    simulation.reporters.clear()
    simulation.currentStep = 0

    # --- REPORTERS ---
    # 1. Console Reporter
    simulation.reporters.append(
        StateDataReporter(
            stdout,
            500,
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

    heavy_atoms = [
        atom.index
        for atom in topology.atoms()
        if atom.element is not None
        and atom.element.symbol != "H"
        and atom.residue.name not in ("HOH", "WAT")
    ]

    # iterate schedule
    for k_value in restraint_schedule:
        logger.info("  Running with restraint k = %s kJ/(mol*nm^2)", k_value)
        for force_index in range(restraint_force.getNumParticles()):
            particle_index = (
                restraint_force.getParticleParameters(force_index)[0]
                if False
                else heavy_atoms[force_index]
            )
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

    # remove barostat if you want (barostat is the last added force)
    system.removeForce(system.getNumForces() - 1)


def equilibrate(name, input_subdir, output_base_dir):
    """
    Sets up logging, copies previous logs if they exist, and runs equilibration.
    """
    pdb_file = os.path.join(input_subdir, name + ".pdb")

    # Create specific output directory
    output_dir = os.path.join(output_base_dir, name)
    os.makedirs(output_dir, exist_ok=True)

    # --- LOGGING SETUP ---
    input_log_path = os.path.join(input_subdir, f"{name}.log")
    output_log_path = os.path.join(output_dir, f"{name}.log")
    if os.path.exists(input_log_path):
        try:
            shutil.copy2(input_log_path, output_log_path)
        except OSError as e:
            logger.info(f"Warning: Could not copy log file: {e}")

    file_handler = utils.add_complex_specific_logger(logger, name, output_log_path)

    try:
        logger.info(f"========== Starting Equilibration: {name} ==========")
        if os.path.exists(input_log_path):
            logger.info(f"Previous log file copied from: {input_log_path}")

        pdb = PDBFile(pdb_file)

        simulation, system, integrator = utils.simulation_startup(
            pdb.topology,
            pdb.positions,
        )
        platform = simulation.context.getPlatform()
        logger.info(f"OpenMM is computing on platform: {platform.getName()}")
        logger.info("Equilibrating %s...", pdb_file)

        nvt_equil_time_in_ps = 10.0  # total NVT equilibration time in ps

        # Run NVT (Pass log path so OpenMM reporter writes there too)
        positions, restraint_force = nvt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            nvt_equil_time_in_ps=nvt_equil_time_in_ps,
        )

        npt_equil_time_in_ps = 10.0  # total NPT equilibration time in ps

        # Run NPT (Pass log path so OpenMM reporter writes there too)
        npt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            restraint_positions=positions,
            restraint_force=restraint_force,
            npt_equil_time_in_ps=npt_equil_time_in_ps,
        )

        logger.info("Saving equilibrated system...")
        checkpoint_file = os.path.join(output_dir, name + ".chk")
        simulation.saveCheckpoint(checkpoint_file)

        with open(os.path.join(output_dir, name + ".pdb"), "w") as f:
            PDBFile.writeFile(
                simulation.topology,
                simulation.context.getState(getPositions=True).getPositions(),
                f,
            )

        utils.copy_complex_files(
            name,
            input_subdir,
            output_dir,
            pkl=True,
        )

        logger.info(f"========== Equilibration Complete: {name} ==========")

    except Exception as e:
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        # Crucial: Clean up handler so we don't write to this file for the next row
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )

    parser.add_argument(
        "--input_dir",
        help="Directory containing energy minimized PDB files to equilibrate",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Directory to save equilibrated systems",
        required=True,
    )
    args = parser.parse_args()

    # Iterate over all directories in input_dir
    if not os.path.exists(args.input_dir):
        raise FileNotFoundError(f"Input directory not found: {args.input_dir}")

    input_dirs = [
        os.path.join(args.input_dir, d)
        for d in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, d))
    ]

    if not input_dirs:
        logger.warning(f"No subdirectories found in {args.input_dir}")

    # --- MAIN LOOP ---
    for input_subdir in input_dirs:
        name = os.path.basename(input_subdir)
        required_files = [f"{name}.pdb", f"{name}.pkl", f"{name}.log"]
        missing_files = [
            f
            for f in required_files
            if not os.path.exists(os.path.join(input_subdir, f))
        ]
        if missing_files:
            logger.warning(
                f"Skipping {name}: Missing required files in {input_subdir}: {', '.join(missing_files)}",
            )
            utils.copy_complex_files(
                name,
                input_subdir,
                args.output_dir,
                pdb=True,
                chk=True,
                dcd=True,
                pkl=True,
                log=True,
            )
            continue
        equilibrate(name, input_subdir, args.output_dir)

    logger.info("All equilibrations complete.")


if __name__ == "__main__":
    # --- GLOBAL LOGGING SETUP (CONSOLE) ---
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)

    console_handler = logging.StreamHandler(stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)

    root_logger.addHandler(console_handler)

    main()
