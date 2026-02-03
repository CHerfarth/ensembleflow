#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback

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
    config,
):
    """
    Performs NVT equilibration with position restraints.
    """
    equil_cfg = config["equilibration"]
    shared_cfg = config["shared"]
    nvt_equil_time_in_ps = equil_cfg["nvt_time"]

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
        equil_cfg["restraint_constant"]
        * openmm.unit.kilojoule_per_mole
        / openmm.unit.nanometer**2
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
        equil_cfg["temperature_start"],
        shared_cfg["temperature"],
        num=equil_cfg["heating_stages"],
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
    config,
):
    """
    Performs NPT equilibration with releasing position restraints.
    """
    equil_cfg = config["equilibration"]
    npt_equil_time_in_ps = equil_cfg["npt_time"]

    # add barostat
    barostat = openmm.MonteCarloBarostat(
        equil_cfg["pressure"] * openmm.unit.bar,
        equil_cfg["barostat_temperature"] * openmm.unit.kelvin,
    )
    system.addForce(barostat)

    # reinitialize context because system changed
    simulation.context.reinitialize(preserveState=True)

    restraint_schedule = equil_cfg["restraint_schedule"]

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


def equilibrate(name, input_subdir, output_base_dir, config):
    """
    Sets up logging, copies previous logs if they exist, and runs equilibration.
    """
    pdb_file = os.path.join(input_subdir, name + ".pdb")
    shared_cfg = config["shared"]

    # Create specific output directory
    output_dir = os.path.join(output_base_dir, name)
    os.makedirs(output_dir, exist_ok=True)

    output_log_path = os.path.join(output_dir, f"{name}.log")
    file_handler = utils.add_complex_specific_logger(logger, name, output_log_path)

    try:
        logger.info(f"========== Starting Equilibration: {name} ==========")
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
        platform = simulation.context.getPlatform()
        logger.info(f"OpenMM is computing on platform: {platform.getName()}")
        logger.info("Equilibrating %s...", pdb_file)

        # Run NVT (Pass log path so OpenMM reporter writes there too)
        positions, restraint_force = nvt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            config=config,
        )

        # Run NPT (Pass log path so OpenMM reporter writes there too)
        npt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            restraint_positions=positions,
            restraint_force=restraint_force,
            config=config,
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
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    # Load MD configuration
    config = utils.load_md_config(args.mdconfig)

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
        if not os.path.exists(os.path.join(input_subdir, f"{name}.log")):
            logger.warning(
                f"Skipping {name}: Missing log file in {input_subdir}",
            )
            continue
        utils.copy_complex_files(
            name,
            input_subdir,
            os.path.join(args.output_dir, name),
        )
        required_files = [f"{name}.pdb", f"{name}.pkl", f"{name}.log"]
        missing_files = [
            f
            for f in required_files
            if not os.path.exists(os.path.join(input_subdir, f))
        ]
        if missing_files:
            logger.warning(
                f"Skipping {name}: Missing required files in \
                    {input_subdir}: {', '.join(missing_files)}",
            )
            continue
        equilibrate(name, input_subdir, args.output_dir, config)

    logger.info("All equilibrations complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)

    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
