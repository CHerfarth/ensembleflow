#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback

import pdbfixer
from mdflow import utils
from mdflow.filenames import PDBType

logger = logging.getLogger(__name__)


def fix(system_dir, output_dir, config):
    """ """
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(
        logger=logger, system_dir=output_dir,
    )

    try:
        pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)
        fixer = pdbfixer.PDBFixer(filename=pdb_path)

        system_data = utils.get_system_data(system_dir)
        keep_chains = set(system_data.get("receptor_chains") or []) | set(
            system_data.get("ligand_chains") or [],
        )
        if keep_chains:
            all_chain_ids = {chain.id for chain in fixer.topology.chains()}
            remove_chain_ids = sorted(all_chain_ids - keep_chains)
            if remove_chain_ids:
                logger.info(
                    f"Keeping chains {sorted(keep_chains)}; removing {remove_chain_ids}",
                )
                fixer.removeChains(chainIds=remove_chain_ids)
            else:
                logger.info(
                    f"All chains already within {sorted(keep_chains)}; nothing to remove",
                )
        else:
            logger.info(
                "No receptor_chains/ligand_chains specified; keeping all chains",
            )

        logger.info("Finding and fixing missing residues...")
        fixer.findMissingResidues()
        if fixer.missingResidues:
            for (chain_idx, res_idx), residues in fixer.missingResidues.items():
                chain_id = list(fixer.topology.chains())[chain_idx].id
                logger.info(
                    f"  PDBFixer missing residues: chain {chain_id} insert at pos {res_idx}: {residues}",
                )
        else:
            logger.info("  PDBFixer: no missing residues")

        # findMissingResidues() aligns SEQRES against a chain by sliding it
        # across an array spanning the chain's min-to-max PDB residue
        # number - if that span is longer than SEQRES itself (a numbering
        # convention with built-in gaps, e.g. trypsin's chymotrypsinogen-
        # based numbering, or enough insertion codes), the alignment is
        # arithmetically impossible and PDBFixer silently drops the chain
        # from missingResidues entirely. That's indistinguishable from "we
        # checked and nothing's missing" in the log above - flag it here so
        # it isn't read as a confirmed clean bill of health.
        for chain_id, span, seqres_len in utils.unalignable_seqres_chains(fixer):
            logger.warning(
                f"  Chain {chain_id}: PDB-numbering span ({span} positions, "
                f"insertion codes included) exceeds its SEQRES length "
                f"({seqres_len} residues) - PDBFixer cannot align this "
                "chain to SEQRES at all, so 'no missing residues' above "
                "does not mean this chain was actually checked.",
            )

        # SEQRES (preserved since process_row.py stopped round-tripping the
        # raw PDB) includes cloning artifacts/expression tags even though
        # they're not real protein - exclude those from being modeled back
        # in by addMissingAtoms(). Only terminal (open-ended) gaps are
        # checked: a tag can only ever be a leading or trailing addition,
        # never spliced into the middle of the real sequence, and
        # PDBFixer gives no direct PDB numbering for an internal gap
        # anyway - only flanking-residue-based reconstruction, which only
        # applies cleanly when at least one side is a genuine chain end.
        if fixer.missingResidues:
            dbref_range, artifact_residues = utils.parse_dbref_seqadv(pdb_path)
            if dbref_range or artifact_residues:
                sequential_chains = {}
                for key in list(fixer.missingResidues.keys()):
                    chain_idx, index = key
                    chain = list(fixer.topology.chains())[chain_idx]
                    chain_residue_count = len(list(chain.residues()))
                    if index != 0 and index != chain_residue_count:
                        continue  # internal gap - leave PDBFixer's normal handling alone

                    chain_id = chain.id
                    if chain_idx not in sequential_chains:
                        sequential_chains[chain_idx] = utils.chain_numbering_is_sequential(
                            fixer, chain,
                        )
                    if not sequential_chains[chain_idx]:
                        logger.info(
                            f"  Chain {chain_id}: PDB numbering isn't a plain "
                            "sequential count (e.g. a chymotrypsinogen-style "
                            "convention); skipping artifact-filtering for its "
                            "terminal missing-residue group rather than "
                            "guessing residue numbers.",
                        )
                        continue

                    residue_names = fixer.missingResidues[key]
                    positions = utils.missing_residue_positions(
                        chain, index, len(residue_names),
                    )
                    true_range = dbref_range.get(chain_id)

                    flags = [
                        (chain_id, pos) in artifact_residues
                        or (
                            true_range is not None
                            and not (true_range[0] <= pos <= true_range[1])
                        )
                        for pos in positions
                    ]
                    if not any(flags):
                        continue

                    # Excluded positions are always a contiguous run at the
                    # end of the group nearest the true chain boundary - a
                    # SEQADV tag or a DBREF out-of-range stretch is never
                    # spliced into the middle of the genuinely missing
                    # portion. Trim just that run rather than the whole
                    # group, since a leading/trailing gap can be a mix of
                    # real missing residues and an appended tag together.
                    if index == 0:
                        keep_from = 0
                        while keep_from < len(flags) and flags[keep_from]:
                            keep_from += 1
                        trimmed_names = residue_names[keep_from:]
                        trimmed_positions = positions[keep_from:]
                    else:
                        keep_to = len(flags)
                        while keep_to > 0 and flags[keep_to - 1]:
                            keep_to -= 1
                        trimmed_names = residue_names[:keep_to]
                        trimmed_positions = positions[:keep_to]

                    dropped_positions = [p for p, f in zip(positions, flags) if f]
                    logger.info(
                        f"  Trimming missing-residue group chain {chain_id}: "
                        f"dropping positions {dropped_positions} (flagged as "
                        "cloning artifact/expression tag or outside DBREF's "
                        f"true range), keeping {trimmed_positions}",
                    )
                    if trimmed_names:
                        fixer.missingResidues[key] = trimmed_names
                    else:
                        del fixer.missingResidues[key]

        logger.info("Finding and fixing nonstandard residues/atoms...")
        fixer.findNonstandardResidues()
        if fixer.nonstandardResidues:
            for res, std_name in fixer.nonstandardResidues:
                logger.info(
                    f"  PDBFixer nonstandard residue: {res.name} {res.id} chain {res.chain.id} → replaced with {std_name}",
                )
        else:
            logger.info("  PDBFixer: no nonstandard residues")
        fixer.replaceNonstandardResidues()

        logger.info("Finding and fixing missing atoms...")
        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            for res, atoms in fixer.missingAtoms.items():
                logger.info(
                    f"  PDBFixer missing atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}",
                )
        else:
            logger.info("  PDBFixer: no missing heavy atoms")
        if fixer.missingTerminals:
            for res, atoms in fixer.missingTerminals.items():
                logger.info(
                    f"  PDBFixer missing terminal atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}",
                )

        # Decide which chain ends look like truncation artifacts (biskit-
        # style heuristic) rather than real termini. This has to happen
        # here, before addMissingAtoms(): PDBFixer's missingTerminals
        # defaults to adding OXT to every chain-ending residue, which
        # conflicts with an NME cap applied later - a residue can't be both.
        cap_n, cap_c = utils.find_unresolved_termini(fixer.topology)

        for chain_id, residue in cap_c:
            if residue in fixer.missingTerminals:
                logger.info(
                    f"  Suppressing automatic OXT for chain {chain_id} residue "
                    f"{residue.id}: flagged for NME capping instead",
                )
                del fixer.missingTerminals[residue]

        fixer.addMissingAtoms()
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.FIXED,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        termini_to_cap = [
            (chain_id, int(residue.id), "N") for chain_id, residue in cap_n
        ] + [
            (chain_id, int(residue.id), "C") for chain_id, residue in cap_c
        ]
        if termini_to_cap:
            logger.info(f"Flagged termini for capping downstream: {termini_to_cap}")
        system_data["termini_to_cap"] = termini_to_cap
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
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
        pdb_type=PDBType.ORIGINAL,
    ):
        logger.warning("Skipping, since missing required files!")
        return

    fix(args.system_dir, args.output_dir, config)

    logger.info("PDB Fixing complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
