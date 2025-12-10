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
    serialized_data = {
        "topology": topology,
        "system": system_xml,
        "integrator": integrator_xml,
        "checkpoint": checkpoint_data,
    }
    return serialized_data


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
    forcefield = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml")
    return forcefield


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
