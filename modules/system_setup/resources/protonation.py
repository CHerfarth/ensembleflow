#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import tempfile
import traceback

import propka.run
from mdflow import utils
from mdflow.filenames import PDBType
from openmm.app import PDBFile

logger = logging.getLogger(__name__)


def assign_protonation_states(pdb_path, pH, logger):
    """
    Runs PROPKA on the structure and returns a dict mapping
    (chain_id, res_num) -> variant_name for non-default protonation states.

    HIS is split between two tools: PROPKA decides the *charge* (HIP if
    pKa > pH), reduce (run later, in the clean process) decides the neutral
    *tautomer* (HID vs HIE) and ring flip from the H-bond network. Reduce
    scores geometry only, so it can't tell a pH-driven HIP from a neutral
    His - hence HIP comes from here. Neutral His gets no entry and is left
    to reduce. HIP is applied after reduce, in fix_titratable_hydrogens().

    Titratable residues handled:
      HIS : HIP (doubly protonated, +1) if pKa > pH
      ASP : ASH (protonated, neutral) if pKa > pH
      GLU : GLH (protonated, neutral) if pKa > pH
      LYS : LYN (deprotonated, neutral) if pKa < pH
      CYS : CYM (deprotonated, thiolate) if pKa < pH
    """
    mol = propka.run.single(pdb_path, optargs=["--quiet"])
    conformations = mol.conformations
    conformation = conformations.get("", next(iter(conformations.values())))

    variants = {}

    for group in conformation.groups:
        if not hasattr(group, "pka_value") or group.pka_value is None:
            continue

        chain = group.atom.chain_id
        res_id = group.atom.res_num
        res_name = group.residue_type
        pka = group.pka_value

        protonated = pka > pH

        variant = None
        if res_name == "HIS":
            # Logged for every His, not just flipped ones - a His near pH
            # is exactly the case worth checking by eye.
            logger.info(f"  PROPKA: HIS {chain}{res_id} pKa={pka:.2f} (pH {pH})")
            if protonated:
                variant = "HIP"
        elif res_name == "ASP" and protonated:
            variant = "ASH"
        elif res_name == "GLU" and protonated:
            variant = "GLH"
        elif res_name == "LYS" and not protonated:
            variant = "LYN"
        elif res_name == "CYS" and not protonated:
            variant = "CYM"

        if variant is not None:
            variants[(chain, res_id)] = variant
            logger.info(
                f"  PROPKA: {res_name} {chain}{res_id} pKa={pka:.2f} → {variant}",
            )

    logger.info(f"PROPKA assigned {len(variants)} non-default protonation states")
    return variants


def apply_propka_renaming(pdb_text, propka_variants, logger):
    """
    Rewrites residue names in ATOM/HETATM records (columns 17-20) according to
    propka_variants: {(chain_id, res_num): variant_name}.

    HIS is untouched here — reduce assigns HIE/HID/HIP later, in the clean
    process. Only ASP→ASH, GLU→GLH, LYS→LYN, CYS→CYM substitutions are
    applied here.
    """
    if not propka_variants:
        return pdb_text

    out_lines = []
    for line in pdb_text.splitlines(keepends=True):
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 26:
            chain_id = line[21]
            try:
                res_num = int(line[22:26].strip())
            except ValueError:
                out_lines.append(line)
                continue
            key = (chain_id, res_num)
            if key in propka_variants:
                new_name = propka_variants[key]
                old_name = line[17:20]
                line = line[:17] + f"{new_name:<3s}" + line[20:]
                if old_name.strip() != new_name:
                    logger.debug(f"  renamed {old_name.strip()} → {new_name} at {key}")
        out_lines.append(line)
    return "".join(out_lines)


def protonate(system_dir, output_dir, config):
    """ """
    setup_cfg = config["system_setup"]

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        relaxed_pdb = utils.get_from_pdbfile(system_dir, PDBType.RELAXED)
        relaxed_pdb_filepath = utils.get_pdb_filepath(system_dir, PDBType.RELAXED)
        target_pH = setup_cfg.get("protonation_pH", 7.4)

        logger.info(
            f"Running PROPKA at pH {target_pH} (on relaxed heavy-atom structure)...",
        )
        with tempfile.NamedTemporaryFile(
            delete=False,
            suffix=".pdb",
            mode="w",
        ) as propka_in_file:
            propka_in_path = propka_in_file.name

        PDBFile.writeFile(
            relaxed_pdb.topology,
            relaxed_pdb.positions,
            propka_in_path,
            keepIds=True,
        )
        protonation_variants = assign_protonation_states(
            propka_in_path,
            target_pH,
            logger,
        )

        try:
            os.remove(propka_in_path)
        except Exception as e:
            logger.warning(f"Temporary file removal failed: {e}")

        # ASH/GLH are renamed now, before pdb4amber --reduce ever sees this
        # residue - reduce builds the correct extra carboxyl hydrogen for
        # those names just fine. LYN/CYM are deliberately NOT renamed here:
        # reduce doesn't reliably hydrogenate a pre-renamed LYN/CYM
        # residue (see fix_titratable_hydrogens() in utils.py), so those
        # stay as plain LYS/CYS through --reduce and get fixed up
        # afterward in the `clean` process instead. The full variants
        # dict (LYN/CYM/HIP included) is persisted below so that later step
        # knows which residues to touch. HIP is deferred for a different
        # reason: reduce must still see plain HIS so it can pick the ring
        # flip; the HIP rename then just lets tleap add the second ring H.
        early_variants = {
            key: variant
            for key, variant in protonation_variants.items()
            if variant in ("ASH", "GLH")
        }

        with open(relaxed_pdb_filepath) as f:
            reduce_pdb_text = f.read()
        renamed_pdb_text = apply_propka_renaming(
            reduce_pdb_text, early_variants, logger,
        )
        with tempfile.NamedTemporaryFile(
            delete=False,
            suffix=".pdb",
            mode="w",
        ) as propka_renamed_file:
            propka_renamed_file.write(renamed_pdb_text)
            propka_renamed_path = propka_renamed_file.name

        protonated_pdb = PDBFile(propka_renamed_path)

        utils.write_to_pdb_file(
            output_dir,
            PDBType.PROPKA,
            protonated_pdb.topology,
            protonated_pdb.positions,
        )

        try:
            os.remove(propka_renamed_path)
        except Exception as e:
            logger.warning(f"Temporary file removal failed: {e}")

        # Persisted so the `clean` process can apply the deferred LYN/CYM/HIP
        # fixup (fix_titratable_hydrogens) after pdb4amber --reduce runs -
        # see the comment above on why those two aren't renamed here.
        system_data = dict(utils.get_system_data(system_dir))
        system_data["propka_variants"] = protonation_variants
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())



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
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    os.makedirs(args.output_dir, exist_ok=True)
    system_data = dict(utils.get_system_data(args.system_dir))
    utils.dump_system_data(args.output_dir, system_data)
    utils.copy_pdb_files(args.system_dir, args.output_dir)
    utils.move_log_file(args.system_dir, args.output_dir)

    if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
        args.system_dir,
        pdb_type=PDBType.RELAXED,
    ):
        logger.warning("Skipping, since missing required files!")
        return

    protonate(args.system_dir, args.output_dir, config)

    logger.info("Protonation complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
