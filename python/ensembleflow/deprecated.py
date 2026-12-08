"""
Helpers from ensembleflow.utils that currently have no callers in the pipeline.

They are kept (not deleted) in case they're needed again - import from
here as `from ensembleflow.deprecated import ...`. Everything still in
ensembleflow.utils is used by at least one resource script.

Contents:
- serialize_simulation / deserialize_simulation - OpenMM checkpoint
  round-tripping via XmlSerializer; superseded by the checkpoint file
  handling in ensembleflow.utils (get_checkpoint_filepath etc.).
- get_forcefield - ForceField construction; only relevant to the old
  PDBFile-based (non-AMBER-prmtop) simulation startup path.
- copy_system_files - copies every file from one system dir to another;
  superseded by the targeted copy_pdb_files/move_log_file/copy_prmtop_file
  helpers in ensembleflow.utils.
- log_coordinate_stats_prot - protein-only variant of
  ensembleflow.utils.log_coordinate_stats; never wired into any step.
"""

import os
import shutil

import numpy as np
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


def get_forcefield(forcefield_files=None):
    if forcefield_files is None:
        forcefield_files = ["amber19/protein.ff19SB.xml", "amber19/tip3p.xml"]
    return ForceField(*forcefield_files)


def copy_system_files(input_dir, output_dir):
    if not os.path.isdir(input_dir):
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    os.makedirs(output_dir, exist_ok=True)
    for entry in os.listdir(input_dir):
        src_path = os.path.join(input_dir, entry)
        dest_path = os.path.join(output_dir, entry)
        if os.path.isdir(src_path):
            continue
        assert os.path.isfile(src_path)
        shutil.copy2(src_path, dest_path)


def log_coordinate_stats_prot(positions, topology, label, logger):
    coords = np.array(
        [[v.x, v.y, v.z] for v in positions.value_in_unit(openmm.unit.nanometer)],
    )
    protein_indices = [
        atom.index
        for atom in topology.atoms()
        if atom.residue.name not in ("HOH", "WAT", "NA", "CL")
        and atom.element is not None
    ]
    protein_coords = coords[protein_indices]
    centroid = protein_coords.mean(axis=0)
    box = topology.getPeriodicBoxVectors()
    logger.info(f"[COORDS] {label}")
    logger.info(f"  protein centroid (nm): {np.round(centroid, 3)}")
    logger.info(
        f"  protein coord range (nm): {np.round(protein_coords.min(axis=0), 3)} "
        f"to {np.round(protein_coords.max(axis=0), 3)}",
    )
    logger.info(f"  box vectors (nm): {box}")
