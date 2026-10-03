#!/usr/bin/env python3
"""
Rebuilds the extracted ligand with correct bond orders and a physiological
protonation state, ready for antechamber.

Antechamber's bond-order/valence perception from a bare PDB is unreliable,
and - unlike PROPKA/reduce for the protein - it does not decide a
protonation state for you: it faithfully parameterizes whatever geometry
and formal charge it's handed, silently. So this step:

  1. Takes the CSV-supplied reference SMILES (the ligand's connectivity -
     crystallographic coordinates alone carry no bond-order information)
     and, unless ligand_parameterization.protonate is false, runs it
     through dimorphite-dl at the configured pH to pick the dominant
     tautomer/ionization state - the small-molecule analogue of what
     PROPKA does for the protein's titratable residues. With protonate
     disabled, ligand_smiles is used exactly as given (dimorphite-dl isn't
     imported at all in that case, so it doesn't need to be installed) -
     useful for a first pipeline test, but the resulting ionization state
     is only as correct as whatever you wrote into ligand_smiles.
  2. Transfers that bond-order/formal-charge state onto the crystal
     structure's actual heavy-atom coordinates via
     AssignBondOrdersFromTemplate, instead of trusting antechamber to
     infer connectivity from interatomic distances alone.
  3. Adds explicit hydrogens with idealized 3D positions consistent with
     that heavy-atom skeleton. This is geometry placement, not a QM/MM
     optimization - antechamber's own AM1-BCC step needs plausible
     geometry to compute charges from, not necessarily a minimized one.

The resulting molecule's net formal charge becomes antechamber's `-nc` in
parameterize_ligand.py.
"""

import argparse
import logging
import os
import sys
import traceback

from mdflow import utils
from mdflow.filenames import LigandPDBType
from rdkit import Chem
from rdkit.Chem import AllChem, rdmolops

logger = logging.getLogger(__name__)


def _assign_pdb_metadata(mol, resname):
    """
    Ensures every atom - heavy atoms carried over from the crystal PDB, plus
    the new H's from AddHs - has a residue name antechamber/tleap expect and
    a unique atom name (AddHs doesn't set PDB metadata on the atoms it
    creates).
    """
    seen_names = set()
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is None:
            info = Chem.AtomPDBResidueInfo()
            info.SetResidueName(f"{resname:<3s}"[:3])
            info.SetResidueNumber(1)
            info.SetChainId("L")
            info.SetIsHeteroAtom(True)
            info.SetName("")
            atom.SetMonomerInfo(info)
        else:
            info.SetResidueName(f"{resname:<3s}"[:3])

        name = info.GetName().strip()
        if not name or name in seen_names:
            base = atom.GetSymbol()
            idx = 1
            while f"{base}{idx}" in seen_names:
                idx += 1
            name = f"{base}{idx}"
        seen_names.add(name)
        info.SetName(f"{name:<4s}"[:4])


def build_protonated_ligand(raw_pdb_path, smiles, ph, resname, logger, protonate=True):
    if protonate:
        # Imported here, not at module load, so a run with protonate=false
        # never needs dimorphite-dl installed at all.
        from dimorphite_dl import protonate_smiles

        variants = protonate_smiles(smiles, ph_min=ph, ph_max=ph, precision=0.5)
        if not variants:
            raise ValueError(
                f"dimorphite-dl returned no protonation states for SMILES: {smiles}",
            )
        chosen_smiles = variants[0]
        extra = (
            f" (first of {len(variants)} candidate states)" if len(variants) > 1 else ""
        )
        logger.info(f"dimorphite-dl @ pH {ph}: {smiles} -> {chosen_smiles}{extra}")
    else:
        chosen_smiles = smiles
        logger.warning(
            "ligand_parameterization.protonate=false: using ligand_smiles "
            f"as-is with no pH adjustment ({chosen_smiles}) - fine for a "
            "pipeline smoke test, but verify the ionization state "
            "yourself before trusting the resulting charges.",
        )

    template = Chem.MolFromSmiles(chosen_smiles)
    if template is None:
        raise ValueError(f"RDKit could not parse protonated SMILES: {chosen_smiles}")

    raw_mol = Chem.MolFromPDBFile(raw_pdb_path, removeHs=False, sanitize=False)
    if raw_mol is None:
        raise ValueError(f"RDKit could not parse extracted ligand PDB: {raw_pdb_path}")

    try:
        heavy_atom_mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    except ValueError as e:
        raise ValueError(
            f"Could not match reference SMILES connectivity to the "
            f"extracted crystal coordinates for {resname!r} - heavy atom "
            "counts/graph likely don't match (missing/extra atoms in the "
            "structure, wrong ligand_smiles, or alternate conformers in "
            f"the PDB). ({e})",
        ) from e

    protonated_mol = Chem.AddHs(heavy_atom_mol, addCoords=True)
    _assign_pdb_metadata(protonated_mol, resname)

    net_charge = rdmolops.GetFormalCharge(protonated_mol)
    return protonated_mol, net_charge, chosen_smiles


def protonate_ligand(system_dir, output_dir, config, ligand_templates_dir=None):
    ligand_cfg = config["ligand_parameterization"]

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        system_data = utils.get_system_data(system_dir)
        if not system_data.get("has_ligand"):
            logger.info("No ligand extracted for this system; skipping protonation.")
            utils.dump_system_data(output_dir, system_data)
            return

        resname = system_data["ligand_resname"]

        # A static, published AMBER template (see ligand_templates/) needs
        # none of this: no SMILES-based protonation, no antechamber, just
        # the raw extracted coordinates and the template's own charges -
        # see prepare_tleap.py. Checked independently here (not via a flag
        # threaded from extract_ligand.py) since it's a cheap lookup and
        # every stage should be able to answer "do I have work to do" on
        # its own.
        template = utils.get_ligand_template(
            ligand_templates_dir, resname, logger=logger,
        )
        if template is not None:
            logger.info(
                f"Ligand {resname!r} has a static AMBER template on file - "
                "skipping antechamber-track protonation entirely.",
            )
            utils.dump_system_data(output_dir, system_data)
            return

        smiles = system_data.get("ligand_smiles")
        if not smiles:
            raise ValueError(
                f"ligand_resname={resname!r} was set but ligand_smiles is "
                "missing - a reference SMILES is required to assign "
                "correct bond orders/protonation (the crystal PDB alone "
                "doesn't carry that information).",
            )

        target_pH = (
            ligand_cfg.get("protonation_pH") or config["system_setup"]["protonation_pH"]
        )
        raw_ligand_path = utils.get_ligand_pdb_filepath(system_dir, LigandPDBType.RAW)

        mol, net_charge, chosen_smiles = build_protonated_ligand(
            raw_ligand_path,
            smiles,
            target_pH,
            resname,
            logger,
            protonate=ligand_cfg.get("protonate", True),
        )

        override = ligand_cfg.get("net_charge_override")
        if override is not None:
            logger.warning(
                f"ligand_parameterization.net_charge_override={override} "
                f"overrides the net charge auto-derived from protonation "
                f"at pH {target_pH} ({net_charge:+d}) - make sure this is "
                "intentional.",
            )
            net_charge = int(override)

        logger.info(
            f"Ligand {resname}: {mol.GetNumAtoms()} atoms after "
            f"protonation, net formal charge {net_charge:+d}",
        )

        protonated_path = utils.get_ligand_pdb_filepath(
            output_dir,
            LigandPDBType.PROTONATED,
        )
        Chem.MolToPDBFile(mol, protonated_path)

        # PDB carries no bond-order information, so a cache hit in
        # parameterize_ligand.py (which skips antechamber - and therefore
        # skips antechamber's own from-geometry bond perception too) needs
        # this system's real connectivity from somewhere else. SDF is the
        # cheapest format that preserves the bond orders
        # AssignBondOrdersFromTemplate already assigned correctly above,
        # so a cache hit never has to re-derive or guess them.
        sdf_path = utils.get_ligand_sdf_filepath(output_dir)
        Chem.MolToMolFile(mol, sdf_path)

        system_data["ligand_net_charge"] = net_charge
        system_data["ligand_chosen_smiles"] = chosen_smiles
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed protonating ligand for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--system_dir",
        help="Directory containing all necessary system files",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Output directory",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    parser.add_argument(
        "--ligand_templates_dir",
        help=(
            "Directory of static published AMBER templates (see "
            "ligand_templates/manifest.json). A ligand_resname found "
            "there skips this whole antechamber-track step. Omit to "
            "always run the antechamber track."
        ),
        default=None,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    os.makedirs(args.output_dir, exist_ok=True)
    system_data = dict(utils.get_system_data(args.system_dir))
    utils.dump_system_data(args.output_dir, system_data)
    utils.copy_pdb_files(args.system_dir, args.output_dir)
    utils.move_log_file(args.system_dir, args.output_dir)

    if not utils.system_data_present(args.system_dir):
        logger.warning("Skipping, since missing required files!")
        return

    protonate_ligand(
        args.system_dir,
        args.output_dir,
        config,
        ligand_templates_dir=args.ligand_templates_dir,
    )

    logger.info("Ligand protonation complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
