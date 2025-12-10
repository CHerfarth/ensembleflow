#!/usr/bin/env python3
import os
import argparse
import glob
import openmm
from openmm.app import PDBFile
import numpy as np
import mdflow.utils as utils
from sys import stdout


def nvt_with_restraints(simulation, system, topology, nvt_equil_time_in_ps):
    # define the force (same expression)
    restraint_force = openmm.CustomExternalForce(
        "k*periodicdistance(x, y, z, x0, y0, z0)^2"
    )
    restraint_force.addPerParticleParameter("k")
    restraint_force.addPerParticleParameter("x0")
    restraint_force.addPerParticleParameter("y0")
    restraint_force.addPerParticleParameter("z0")
    system.addForce(restraint_force)

    # Select heavy atoms from the correct topology (openmm.app.Topology)
    heavy_atoms = [
        atom.index
        for atom in topology.atoms()
        if atom.element is not None
        and atom.element.symbol != "H"
        and atom.residue.name not in ("HOH", "WAT")
    ]
    print(f"Number of heavy atoms to restrain: {len(heavy_atoms)}", flush=True)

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

    print("Restraint particles added:", restraint_force.getNumParticles(), flush=True)

    simulation.context.reinitialize(
        preserveState=True
    )  # ok here because we added a force to system

    # Temperatures: use a smooth ramp (more steps)
    temperatures = np.linspace(
        10.0, 298.15, num=8
    )  # e.g. 8 steps from 10 K to 298.15 K

    # number of steps per stage
    step_size = simulation.integrator.getStepSize().value_in_unit(
        openmm.unit.picoseconds
    )
    total_steps = int((nvt_equil_time_in_ps) / (step_size))
    if total_steps < 1:
        total_steps = 1

    simulation.reporters.append(
        openmm.app.StateDataReporter(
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
        )
    )

    # Do not reset velocities every stage; only set them once initially
    first = True
    for temp in temperatures:
        print(f"  Heating to {temp:.2f} K", flush=True)
        simulation.integrator.setTemperature(temp * openmm.unit.kelvin)
        if first:
            simulation.context.setVelocitiesToTemperature(temp * openmm.unit.kelvin)
            first = False
        # run a block of steps for this temperature
        simulation.step(total_steps)

    # return the stored restraint reference positions (as Quantity array) and force object
    return positions, restraint_force


def npt_with_restraints(
    simulation,
    system,
    topology,
    restraint_positions,
    restraint_force,
    npt_equil_time_in_ps,
):
    # add barostat
    barostat = openmm.MonteCarloBarostat(
        1 * openmm.unit.bar, 298.15 * openmm.unit.kelvin
    )
    system.addForce(barostat)

    # reinitialize context because system changed
    simulation.context.reinitialize(preserveState=True)

    restraint_schedule = [500.0, 250.0, 100.0, 50.0, 10.0, 0.0, 0.0]

    # compute steps
    step_size = simulation.integrator.getStepSize().value_in_unit(
        openmm.unit.picoseconds
    )
    total_steps = int((npt_equil_time_in_ps * 1.0) / (step_size))
    if total_steps < 1:
        total_steps = 1

    simulation.reporters.clear()
    simulation.currentStep = 0
    simulation.reporters.append(
        openmm.app.StateDataReporter(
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
        )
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
        print(f"  Running with restraint k = {k_value} kJ/(mol*nm^2)", flush=True)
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


def equilibrate(name, input_dir, output_dir):
    pdb_file = os.path.join(input_dir, name + ".pdb")
    pdb = PDBFile(pdb_file)
    simulation, system, integrator = utils.simulation_startup(
        pdb.topology, pdb.positions
    )
    print(f"Equilibrating {pdb_file}...")
    nvt_equil_time_in_ps = 10.0  # total NVT equilibration time in ps
    positions, restraint_force = nvt_with_restraints(
        simulation=simulation,
        system=system,
        topology=pdb.topology,
        nvt_equil_time_in_ps=nvt_equil_time_in_ps,
    )
    npt_equil_time_in_ps = 10.0  # total NPT equilibration time in ps
    npt_with_restraints(
        simulation=simulation,
        system=system,
        topology=pdb.topology,
        restraint_positions=positions,
        restraint_force=restraint_force,
        npt_equil_time_in_ps=npt_equil_time_in_ps,
    )
    print("Saving equilibrated system")
    checkpoint_file = os.path.join(output_dir, name + ".chk")
    simulation.saveCheckpoint(checkpoint_file)
    PDBFile.writeFile(
        simulation.topology,
        simulation.context.getState(getPositions=True).getPositions(),
        open(os.path.join(output_dir, name + ".pdb"), "w"),
    )
    os.symlink(
        os.path.join(input_dir, name + ".dcd"), os.path.join(output_dir, name + ".dcd")
    )
    os.symlink(
        os.path.join(input_dir, name + ".pkl"), os.path.join(output_dir, name + ".pkl")
    )
    print(f"Equilibrated system saved to {output_dir}")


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
    pdb_files = glob.glob(os.path.join(args.input_dir, "*.pdb"))
    if not pdb_files:
        raise FileNotFoundError(f"No pdb files found in {args.input_dir}")

    for pdb_file in pdb_files:
        name = os.path.basename(pdb_file).replace(".pdb", "")
        # check if dcd file exists
        if not os.path.exists(os.path.join(args.input_dir, name + ".dcd")):
            raise FileNotFoundError(f"No dcd file found for {name} in {args.input_dir}")
        if not os.path.exists(os.path.join(args.input_dir, name + ".pkl")):
            raise FileNotFoundError(
                f"No data file found for {name} in {args.input_dir}"
            )
        if not os.path.exists(os.path.join(args.input_dir, name + ".chk")):
            raise FileNotFoundError(
                f"No checkpoint file found for {name} in {args.input_dir}"
            )
        equilibrate(name, args.input_dir, args.output_dir)

    print("\nProcessing complete.")


if __name__ == "__main__":
    main()
