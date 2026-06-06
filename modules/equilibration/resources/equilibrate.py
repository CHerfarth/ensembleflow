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

logger = logging.getLogger(__name__)


def write_checkpoint(topology, positions, path, label, logger):
    """Helper to write a checkpoint PDB and log it."""
    with open(path, "w") as f:
        PDBFile.writeFile(topology, positions, f)
    logger.info(f"[CHECKPOINT] {label} -> {path}")


def log_coordinate_stats(positions, topology, label, logger):
    coords = np.array([
        [v.x, v.y, v.z]
        for v in positions.value_in_unit(openmm.unit.nanometer)
    ])
    # only protein atoms for centroid
    protein_indices = [
        atom.index for atom in topology.atoms()
        if atom.residue.name not in ("HOH", "WAT", "NA", "CL")
        and atom.element is not None
    ]
    protein_coords = coords[protein_indices]
    centroid = protein_coords.mean(axis=0)
    box = topology.getPeriodicBoxVectors()

    logger.info(f"[COORDS] {label}")
    logger.info(f"  protein centroid (nm): {np.round(centroid, 3)}")
    logger.info(f"  protein coord range (nm): {np.round(protein_coords.min(axis=0), 3)} to {np.round(protein_coords.max(axis=0), 3)}")
    logger.info(f"  box vectors (nm): {box}")

def nvt_with_restraints(simulation, system, topology, config, nvt_dcd_path=None):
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

    step_size = simulation.integrator.getStepSize().value_in_unit(openmm.unit.picoseconds)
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
    if nvt_dcd_path:
        simulation.reporters.append(
            openmm.app.DCDReporter(
                nvt_dcd_path,
                equil_cfg["reporter_frequency"],
                enforcePeriodicBox=False,
                # atomSubset=heavy_atoms,
            )
        )
        logger.info(f"NVT trajectory will be written to: {nvt_dcd_path}")
    



    first = True
    for temp in temperatures:
        logger.info("  Heating to %.2f K", temp)
        simulation.integrator.setTemperature(temp * openmm.unit.kelvin)
        if first:
            simulation.context.setVelocitiesToTemperature(temp * openmm.unit.kelvin)
            first = False
        simulation.step(total_steps)

    return positions, restraint_force, heavy_atoms #changed it to return heavy_atoms too so that we can pass it to the npt without redefining it there


    

def npt_with_restraints(simulation, system, topology, restraint_positions, restraint_force, config, heavy_atoms, npt_dcd_path=None):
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

    step_size = simulation.integrator.getStepSize().value_in_unit(openmm.unit.picoseconds)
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

    #heavy_atoms = heavy_atoms #changed: defined it in nvt and passed it as an argument instead of redefining it here

    # --- NPT DCD trajectory ---
    if npt_dcd_path:
        simulation.reporters.append(
            openmm.app.DCDReporter(
                npt_dcd_path,
                equil_cfg["reporter_frequency"],
                enforcePeriodicBox=False,
                # atomSubset=heavy_atoms,
            )
        )
        logger.info(f"NPT trajectory will be written to: {npt_dcd_path}")
 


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
                    x, y, z,
                ],
            )
        restraint_force.updateParametersInContext(simulation.context)
        simulation.step(total_steps)

    system.removeForce(system.getNumForces() - 1)


def equilibrate(name, input_subdir, output_base_dir, config):
    """
    Sets up logging and runs NVT + NPT equilibration.
    """
    pdb_file = os.path.join(input_subdir, name + ".pdb") #supposed to be the file out of the minimization 
    shared_cfg = config["shared"]


    # --- Directory structure ---
    output_dir  = os.path.join(output_base_dir, name)
    dir_1_nvt   = os.path.join(output_dir, "1_nvt")
    dir_2_npt   = os.path.join(output_dir, "2_npt")
    for d in [output_dir, dir_1_nvt, dir_2_npt]:
        os.makedirs(d, exist_ok=True)

    file_handler = utils.add_complex_specific_logger(
        logger, name, os.path.join(output_dir, f"{name}.log")
    )

    try:
        logger.info(f"========== Starting Equilibration: {name} ==========")
        pdb = PDBFile(pdb_file)

        # --- CHECKPOINT 1 for coords: log coords on input ---
        log_coordinate_stats(
            pdb.positions,
            pdb.topology,
            "Input PDB (pre-equilibration)",
            logger,
        )
        #topology atom positions etc will come from the PDB file 
        simulation, system, integrator = utils.simulation_startup(
            pdb.topology, #used for system forces 
            pdb.positions, #initial positions that will be overwritten 
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            forcefield_files=shared_cfg["forcefield_files"],
        )
        # now override positions + velocities + box vectors with checkpoint
        checkpoint_path = os.path.join(input_subdir, name + ".chk")
        if os.path.exists(checkpoint_path):
            simulation.loadCheckpoint(checkpoint_path)
            logger.info(f"Loaded minimization checkpoint from {checkpoint_path}")
        else:
            logger.warning("No checkpoint found, starting from PDB positions")

        #i added to check/ensure pbc 
        print(f"Does the system use PBC? : {system.usesPeriodicBoundaryConditions()}")


        platform = simulation.context.getPlatform()
        logger.info(f"OpenMM is computing on platform: {platform.getName()}")
        logger.info("Equilibrating %s...", pdb_file)

        # --- 1_nvt ---
        positions, restraint_force, heavy_atoms = nvt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            config=config,
            nvt_dcd_path=os.path.join(dir_1_nvt, f"6_e_{name}_nvt.dcd"),
        )

        nvt_positions = simulation.context.getState(getPositions=True).getPositions()
 
        # --- CHECKPOINT 2: log coords after NVT ---
        log_coordinate_stats(
            nvt_positions,
            simulation.topology,
            "After NVT equilibration",
            logger,
        )
 
        write_checkpoint(
            simulation.topology,
            nvt_positions,
            os.path.join(dir_1_nvt, f"6_e_{name}_nvt.pdb"),
            "After NVT equilibration",
            logger,
        )

        # --- 2_npt ---
        npt_with_restraints(
            simulation=simulation,
            system=system,
            topology=pdb.topology,
            restraint_positions=positions,
            restraint_force=restraint_force,
            config=config,
            heavy_atoms=heavy_atoms,
            npt_dcd_path=os.path.join(dir_2_npt, f"7_e_{name}_npt.dcd"),
        )   

        npt_positions = simulation.context.getState(getPositions=True).getPositions()
 
        # --- CHECKPOINT 3: log coords after NPT ---
        log_coordinate_stats(
            npt_positions,
            simulation.topology,
            "After NPT equilibration",
            logger,
        )
 
        write_checkpoint(
            simulation.topology,
            npt_positions,
            os.path.join(dir_2_npt, f"7_e_{name}_npt.pdb"),
            "After NPT equilibration",
            logger,
        )

        # --- Save final outputs at top level --- *this is the same thing as 7_e, it just saves it at the top 
        logger.info("Saving equilibrated system...")
        simulation.saveCheckpoint(os.path.join(output_dir, name + ".chk"))

        with open(os.path.join(output_dir, name + ".pdb"), "w") as f:
            PDBFile.writeFile(
                simulation.topology,
                npt_positions,
                f,
            )

        logger.info(f"========== Equilibration Complete: {name} ==========")

    except Exception as e:
        logger.error(f"Failed processing {name}: {e}")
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

    if not os.path.exists(args.input_dir):
        raise FileNotFoundError(f"Input directory not found: {args.input_dir}")

    input_dirs = [
        os.path.join(args.input_dir, d)
        for d in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, d))
    ]

    if not input_dirs:
        logger.warning(f"No subdirectories found in {args.input_dir}")

    for input_subdir in input_dirs:
        name = os.path.basename(input_subdir)
        if not os.path.exists(os.path.join(input_subdir, f"{name}.log")):
            logger.warning(f"Skipping {name}: Missing log file in {input_subdir}")
            continue
        utils.copy_complex_files(name, input_subdir, os.path.join(args.output_dir, name))
        required_files = [f"{name}.pdb", f"{name}.pkl", f"{name}.log"]
        missing_files = [
            f for f in required_files
            if not os.path.exists(os.path.join(input_subdir, f))
        ]
        if missing_files:
            logger.warning(
                f"Skipping {name}: Missing required files in {input_subdir}: {', '.join(missing_files)}"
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