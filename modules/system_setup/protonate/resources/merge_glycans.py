#!/usr/bin/env python3
"""
Merges the glycans from extract_glycans back into the relaxed PDB, before
renumbering and protonation. With the sugars present, reduce sees the
Asn ND2-C1 bond and doesn't flip a glycosylated Asn amide (3MJ9 A69),
and PROPKA sees the sugars' environment.

Writes 03b_glycans_merged.pdb: the relaxed PDB with the glycan atoms (and
their TERs, one per sugar residue) appended, or an unchanged copy when the
system has no glycans. Sets system_data["has_glycans"] and, if true,
system_data["glycan_residues"].

The glycan coordinates come from the original PDB, so the protein must not
have moved since then: FastRelax together with glycans raises.
"""

import logging
import shutil
import traceback

from ensembleflow import utils
from ensembleflow.filenames import PDBType
from ensembleflow.step import PipelineStep

logger = logging.getLogger(__name__)

# Records that end the coordinate section; the glycans go in before them.
TRAILER_RECORDS = ("CONECT", "MASTER", "END")


def merge_glycans(protein_pdb_path, glycans_pdb_path, out_path):
    """
    Inserts the glycan atoms (and their TERs) after the last coordinate
    record of the protein PDB, renumbering their atom serials to follow on.
    Returns the glycan atom count.
    """
    with open(protein_pdb_path) as f:
        lines = f.read().splitlines()
    split = next(
        (i for i, ln in enumerate(lines) if ln.startswith(TRAILER_RECORDS)),
        len(lines),
    )
    body, trailer = lines[:split], lines[split:]
    if not any(ln.startswith("END") for ln in trailer):
        trailer.append("END")

    serial = max(int(ln[6:11]) for ln in body if ln.startswith(("ATOM", "HETATM")))

    glycan = []
    with open(glycans_pdb_path) as f:
        for line in f.read().splitlines():
            if line.startswith("HETATM"):
                serial += 1
                glycan.append(line[:6] + f"{serial:5d}" + line[11:])
            elif line.startswith("TER"):
                glycan.append("TER")

    # Keep the last protein/ligand residue and the first sugar apart.
    if glycan and body and body[-1].startswith(("ATOM", "HETATM")):
        body.append("TER")

    with open(out_path, "w") as f:
        f.write("\n".join(body + glycan + trailer) + "\n")
    return sum(ln.startswith("HETATM") for ln in glycan)


def merge(system_dir, glycan_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        relaxed_pdb = utils.get_pdb_filepath(system_dir, PDBType.RELAXED)
        merged_pdb = utils.get_pdb_filepath(output_dir, PDBType.WITH_GLYCANS)

        system_data = dict(utils.get_system_data(output_dir))
        glycan_data = utils.get_system_data(glycan_dir)
        has_glycans = bool(glycan_data.get("has_glycans"))
        system_data["has_glycans"] = has_glycans

        if not has_glycans:
            logger.info("No glycans for this system")
            shutil.copyfile(relaxed_pdb, merged_pdb)
        else:
            if config["system_setup"].get("run_fastrelax", False):
                raise ValueError(
                    "FastRelax is on and the system has glycans: the glycans "
                    "keep their original coordinates, so the moved protein "
                    "would no longer be linked to them. Set run_fastrelax: "
                    "false.",
                )
            glycan_residues = glycan_data["glycan_residues"]
            system_data["glycan_residues"] = glycan_residues
            n_atoms = merge_glycans(
                relaxed_pdb,
                utils.get_glycans_raw_filepath(glycan_dir),
                merged_pdb,
            )
            logger.info(
                f"Merged {n_atoms} glycan atoms ({len(glycan_residues)} residues) "
                f"-> {merged_pdb}",
            )

        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())
        raise

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class MergeGlycans(PipelineStep):
    def add_arguments(self, parser):
        parser.add_argument(
            "--glycan_dir",
            help="Directory with this row's extract_glycans output.",
            required=True,
        )

    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.RELAXED,
        )

    def run(self, system_dir, output_dir, config, args):
        merge(system_dir, args.glycan_dir, output_dir, config)
        logger.info("Glycan merge complete.")


if __name__ == "__main__":
    MergeGlycans().execute()
