from openmm import XMLSerializer
from openmm.app import Simulation

def serialize_simulation(topology, system, integrator, simulation):
    system_xml = XMLSerializer.serialize(system)
    integrator_xml = XMLSerializer.serialize(integrator)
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
    system = XMLSerializer.deserialize(serialized_data["system"])
    integrator = XMLSerializer.deserialize(serialized_data["integrator"])
    checkpoint_data = serialized_data["checkpoint"]
    simulation = Simulation(topology, system, integrator)
    checkpoint_file = "temp_checkpoint.chk"
    with open(checkpoint_file, "wb") as f:
        f.write(checkpoint_data)
    simulation.loadCheckpoint(checkpoint_file)
    return simulation