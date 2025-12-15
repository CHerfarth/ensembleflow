import logging
import shutil
import os
import openmm
from openmm import XmlSerializer
from openmm.app import ForceField, Simulation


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


def get_forcefield():
    return ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml")


def simulation_startup(topology, positions):
    forcefield = get_forcefield()
    system = forcefield.createSystem(
        topology,
        nonbondedMethod=openmm.app.PME,
        nonbondedCutoff=1.0 * openmm.unit.nanometer,
        constraints=openmm.app.HBonds,
    )
    integrator = openmm.LangevinIntegrator(
        298.15 * openmm.unit.kelvin,
        1.0 / openmm.unit.picosecond,
        0.002 * openmm.unit.picoseconds,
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

def copy_complex_files(name, input_dir, output_dir, pdb=False, chk=False, dcd=False, pkl=False, log=False):
    file_types = {
        "pdb": pdb,
        "chk": chk,
        "dcd": dcd,
        "pkl": pkl,
    }

    for ext, should_copy in file_types.items():
        if should_copy:
            src_file = os.path.join(input_dir, f"{name}.{ext}")
            dest_file = os.path.join(output_dir, f"{name}.{ext}")
            if os.path.exists(src_file):
                os.symlink(
                    src_file,
                    dest_file,
                )
