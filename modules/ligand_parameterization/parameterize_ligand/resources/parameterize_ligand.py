#!/usr/bin/env python3
"""
Runs antechamber (AM1-BCC charges, GAFF2 atom types) and parmchk2 (fills
in any bonded/van der Waals parameters GAFF2 doesn't already have) on the
protonated ligand, producing the .mol2/.frcmod pair tleap needs to build
this ligand alongside the protein (see prepare_tleap.py).

When --cache_dir is set (see ligand_param_cache.py), this is skipped for
any ligand whose exact chemical identity (resname, chosen protonation
state, charge method, atom type, net charge) has already been
parameterized by an earlier system - AM1-BCC charges and GAFF2 types
don't depend on which protein the ligand is bound to, only its own
chemistry, so recomputing them per system is pure repeated work once
more than one complex shares the same cofactor. This system's own
extracted+protonated geometry (real crystallographic pose) is still
used either way - only the expensive antechamber/AM1-BCC computation is
skipped on a cache hit, never this system's actual coordinates.
"""

import logging
import os
import shutil
import subprocess
import traceback

import ligand_param_cache as lpc
from mdflow import utils
from mdflow.filenames import LigandPDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


def _run(cmd, cwd, logger):
    logger.info(f"$ {' '.join(cmd)}")
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if result.stdout:
        logger.info(result.stdout.strip())
    if result.stderr:
        logger.info(result.stderr.strip())
    if result.returncode != 0:
        raise RuntimeError(f"{cmd[0]} exited {result.returncode}")


def _apply_pdb_atom_names(mol2_path, pdb_path):
    """
    Renames the mol2's atoms to the protonated PDB's atom names, in order.

    antechamber reads the SDF (see _run_antechamber), which has no atom
    names, so it invents its own (C1, O2, ...). The parameter cache looks
    atoms up by the PDB names, so put those back. protonate_ligand.py writes
    the SDF and PDB from one RDKit molecule, so the atom order is the same;
    the element check guards that assumption.
    """
    pdb_atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                pdb_atoms.append((line[12:16].strip(), line[76:78].strip().upper()))

    with open(mol2_path) as f:
        lines = f.readlines()
    out, in_atoms, i = [], False, 0
    for line in lines:
        if line.startswith("@<TRIPOS>"):
            in_atoms = line.startswith("@<TRIPOS>ATOM")
        elif in_atoms and line.strip():
            parts = line.split()
            name, element = pdb_atoms[i]
            mol2_element = "".join(c for c in parts[1] if c.isalpha()).upper()
            if not mol2_element.startswith(element[:1]):
                raise ValueError(
                    f"mol2 atom {i + 1} ({parts[1]}) doesn't match PDB atom "
                    f"{name} ({element}) - atom order differs between "
                    "antechamber's output and the protonated PDB.",
                )
            parts[1] = name
            line = " ".join(parts) + "\n"
            i += 1
        out.append(line)
    if i != len(pdb_atoms):
        raise ValueError(
            f"mol2 has {i} atoms but the protonated PDB has {len(pdb_atoms)}",
        )
    with open(mol2_path, "w") as f:
        f.writelines(out)


def _run_antechamber(
    sdf_path,
    protonated_path,
    mol2_path,
    frcmod_path,
    resname,
    net_charge,
    ligand_cfg,
    output_dir,
):
    atom_type = ligand_cfg.get("atom_type", "gaff2")
    _run(
        [
            "antechamber",
            # The SDF, not the PDB: it carries the bond orders and formal
            # charges from protonate_ligand.py. From the PDB, antechamber has
            # to guess bond orders itself, and its bondtype step segfaults on
            # charged polyphosphates (GDP in 5KXH).
            "-i",
            os.path.abspath(sdf_path),
            "-fi",
            "mdl",
            "-o",
            os.path.abspath(mol2_path),
            "-fo",
            "mol2",
            "-c",
            ligand_cfg.get("charge_method", "bcc"),
            "-at",
            atom_type,
            "-nc",
            str(net_charge),
            "-rn",
            resname,
            "-pf",
            "y",
        ],
        cwd=output_dir,
        logger=logger,
    )
    if not os.path.isfile(mol2_path):
        raise RuntimeError("antechamber did not produce the expected .mol2 output")
    _apply_pdb_atom_names(mol2_path, protonated_path)

    _run(
        [
            "parmchk2",
            "-i",
            os.path.abspath(mol2_path),
            "-f",
            "mol2",
            "-o",
            os.path.abspath(frcmod_path),
            "-s",
            atom_type,
        ],
        cwd=output_dir,
        logger=logger,
    )
    if not os.path.isfile(frcmod_path):
        raise RuntimeError("parmchk2 did not produce the expected .frcmod output")


def parameterize_ligand(
    system_dir,
    output_dir,
    config,
    cache_dir=None,
    ligand_templates_dir=None,
):
    ligand_cfg = config["ligand_parameterization"]

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        system_data = utils.get_system_data(system_dir)
        if not system_data.get("has_ligand"):
            logger.info("No ligand for this system; skipping antechamber/parmchk2.")
            utils.dump_system_data(output_dir, system_data)
            return

        resname = system_data["ligand_resname"]

        # Same short-circuit as protonate_ligand.py: a templated ligand
        # never went through antechamber-track protonation, so
        # ligand_net_charge/ligand_chosen_smiles were never set for it -
        # nothing here to do either, tleap loads it directly in
        # prepare_tleap.py.
        template = utils.get_ligand_template(
            ligand_templates_dir,
            resname,
            logger=logger,
        )
        if template is not None:
            logger.info(
                f"Ligand {resname!r} has a static AMBER template on file - "
                "skipping antechamber/parmchk2 entirely.",
            )
            utils.dump_system_data(output_dir, system_data)
            return

        net_charge = system_data["ligand_net_charge"]
        chosen_smiles = system_data["ligand_chosen_smiles"]
        charge_method = ligand_cfg.get("charge_method", "bcc")
        atom_type = ligand_cfg.get("atom_type", "gaff2")

        protonated_path = utils.get_ligand_pdb_filepath(
            system_dir,
            LigandPDBType.PROTONATED,
        )
        sdf_path = utils.get_ligand_sdf_filepath(system_dir)
        mol2_path = utils.get_ligand_mol2_filepath(output_dir)
        frcmod_path = utils.get_ligand_frcmod_filepath(output_dir)

        key = None
        used_cache = False
        if cache_dir:
            key = lpc.cache_key(
                resname,
                chosen_smiles,
                charge_method,
                atom_type,
                net_charge,
            )
            atom_params, cached_frcmod = lpc.load_entry(cache_dir, key)
            if atom_params is not None:
                try:
                    lpc.build_mol2_from_cache(
                        sdf_path,
                        protonated_path,
                        resname,
                        atom_params,
                        mol2_path,
                    )
                    shutil.copy2(cached_frcmod, frcmod_path)
                    used_cache = True
                    logger.info(
                        f"Ligand {resname} (cache key {key}): reused cached "
                        f"GAFF2 types/AM1-BCC charges from an earlier system "
                        "with the same chemistry, applied to this system's "
                        f"own extracted geometry -> {mol2_path}, {frcmod_path}",
                    )
                except (KeyError, ValueError) as e:
                    logger.warning(
                        f"Ligand {resname} (cache key {key}): cached "
                        f"parameters didn't cleanly apply to this system's "
                        f"ligand ({e}) - falling back to running antechamber "
                        "fresh for this system instead of risking a "
                        "partially-parameterized ligand.",
                    )
            else:
                logger.info(
                    f"Ligand {resname} (cache key {key}): no cache entry yet "
                    "- running antechamber/parmchk2 and storing the result "
                    "for later systems with the same ligand chemistry.",
                )

        if not used_cache:
            _run_antechamber(
                sdf_path,
                protonated_path,
                mol2_path,
                frcmod_path,
                resname,
                net_charge,
                ligand_cfg,
                output_dir,
            )
            logger.info(f"Ligand {resname} parameterized -> {mol2_path}, {frcmod_path}")

            if cache_dir and key is not None:
                try:
                    atom_params = lpc.parse_mol2_atom_params(mol2_path)
                    lpc.store_entry(cache_dir, key, atom_params, frcmod_path)
                    logger.info(
                        f"Stored parameters for cache key {key} for later systems.",
                    )
                except Exception as e:
                    # Never let a caching failure fail this system's own,
                    # already-successful parameterization.
                    logger.warning(f"Failed storing cache entry {key}: {e}")

        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed parameterizing ligand for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class ParameterizeLigand(PipelineStep):
    def add_arguments(self, parser):
        parser.add_argument(
            "--cache_dir",
            help=(
                "Shared directory to cache antechamber/parmchk2 output by "
                "ligand chemical identity. Omit or pass an empty string to "
                "disable caching and always run antechamber fresh."
            ),
            default=None,
        )
        parser.add_argument(
            "--ligand_templates_dir",
            help=(
                "Directory of static published AMBER templates (see "
                "ligand_templates/manifest.json). A ligand_resname found "
                "there skips this whole antechamber/parmchk2 step. Omit to "
                "always run the antechamber track."
            ),
            default=None,
        )

    def run(self, system_dir, output_dir, config, args):
        parameterize_ligand(
            system_dir,
            output_dir,
            config,
            cache_dir=args.cache_dir or None,
            ligand_templates_dir=args.ligand_templates_dir,
        )
        logger.info("Ligand parameterization complete.")


if __name__ == "__main__":
    ParameterizeLigand().execute()
