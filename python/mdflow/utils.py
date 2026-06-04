
import logging
import os
import shutil

import openmm
import yaml
from openmm import XmlSerializer
from openmm.app import ForceField, Simulation


def load_md_config(config_path):
    """
    Load MD configuration from a YAML file.

    Args:
        config_path: Path to the md.yaml configuration file

    Returns:
        dict: Configuration dictionary with nested sections
    """
    with open(config_path) as f:
        return yaml.safe_load(f)


def serialize_simulation(topology, system, integrator, simulation):
    system_xml = XmlSerializer.serialize(system)
    integrator_xml = XmlSerializer.serialize(integrator)
    checkpoint_file = "checkpoint.chk"
    simulation.saveCheckpoint(checkpoint_file)
    with open(checkpoint_file, "rb") as f:
        checkpoint_data = f.read()
    return {
        "topology": topology,
        "system": system_xml,
        "integrator": integrator_xml,
        "checkpoint": checkpoint_data,
    }


def deserialize_simulation(serialized_data):
    topology = serialized_data["topology"]
    system = XmlSerializer.deserialize(serialized_data["system"])
    integrator = XmlSerializer.deserialize(serialized_data["integrator"])
    checkpoint_data = serialized_data["checkpoint"]
    simulation = Simulation(topology, system, integrator)
    checkpoint_file = "temp_checkpoint.chk"
    with open(checkpoint_file, "wb") as f:
        f.write(checkpoint_data)
    simulation.loadCheckpoint(checkpoint_file)
    return simulation


def get_forcefield(forcefield_files=None):
    if forcefield_files is None:
        forcefield_files = ["amber19/protein.ff19SB.xml", "amber19/tip3p.xml"]
    return ForceField(*forcefield_files)


def simulation_startup(
    topology,
    positions,
    temperature=298.15,
    friction=1.0,
    timestep=0.002,
    nonbonded_cutoff=1.0,
    forcefield_files=None,
):
    """
    Initialize an OpenMM simulation with the given parameters.

    Args:
        topology: OpenMM topology object
        positions: Initial positions
        temperature: Temperature in Kelvin (default: 298.15)
        friction: Langevin friction coefficient in 1/ps (default: 1.0)
        timestep: Integration timestep in picoseconds (default: 0.002)
        nonbonded_cutoff: Nonbonded cutoff in nanometers (default: 1.0)
        forcefield_files: List of force field XML files
                            (default: amber19/ff19SB + tip3p)

    Returns:
        tuple: (simulation, system, integrator)
    """
    forcefield = get_forcefield(forcefield_files)
    system = forcefield.createSystem(
        topology,
        nonbondedMethod=openmm.app.PME,
        nonbondedCutoff=nonbonded_cutoff * openmm.unit.nanometer,
        constraints=openmm.app.HBonds,
    )
    integrator = openmm.LangevinIntegrator(
        temperature * openmm.unit.kelvin,
        friction / openmm.unit.picosecond,
        timestep * openmm.unit.picoseconds,
    )
    simulation = Simulation(topology, system, integrator)
    simulation.context.setPositions(positions)
    return simulation, system, integrator


def add_complex_specific_logger(logger, name, log_file_path):
    file_handler = logging.FileHandler(log_file_path, mode="a")
    file_formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
    file_handler.setFormatter(file_formatter)
    logger.addHandler(file_handler)
    return file_handler


def copy_complex_files(_name, input_dir, output_dir, **_file_filters):
    if not os.path.isdir(input_dir):
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    os.makedirs(output_dir, exist_ok=True)
    for entry in os.listdir(input_dir):
        src_path = os.path.join(input_dir, entry)
        dest_path = os.path.join(output_dir, entry)
        if os.path.isdir(src_path):
            continue  # skip subdirectories #CHANGE AT 04.05.2026 FOR DEBUGGING
        assert os.path.isfile(src_path)
        shutil.copy2(src_path, dest_path)
