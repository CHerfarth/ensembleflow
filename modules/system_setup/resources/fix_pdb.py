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

max_fillable_gap = 10 

def fix(system_dir, output_dir, config):
    """ """
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(
        logger=logger, system_dir=output_dir,
    )

    try:
        logger.info("PDBFixing")
        system_data = utils.get_system_data(system_dir)
        pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)

        # A small-molecule ligand (system_data["ligand_resname"]) is handled
        # by the ligand_parameterization module instead - PDBFixer's
        # nonstandard-residue handling and the propka/pdb4amber steps that
        # follow are all built around the 20 standard amino acids and would
        # mishandle it. Strip it out before PDBFixer ever loads the file;
        # ligand_parameterization reads it from this same ORIGINAL pdb.
        ligand_resname = system_data.get("ligand_resname")
        if ligand_resname:
            pdb_path = utils.strip_hetatm_residue(pdb_path, ligand_resname, output_dir)
            logger.info(
                f"Stripped ligand residue {ligand_resname!r} before PDBFixer; "
                "it is parameterized separately by ligand_parameterization",
            )
            
        # Any other HETATM residue - a crystallization additive (glycerol,
        # PEG, a disulfide reagent...), not the declared ligand - has no
        # tleap template and would otherwise reach tleap's final parameter
        # check before failing (see strip_unwanted_hetatms). Strip those
        # too, now that the declared ligand (if any) is already out.
        keep_resnames = (
            utils.STANDARD_AA | utils.WATER_RESNAMES | utils.KNOWN_IONS
        )
        pdb_path = utils.strip_unwanted_hetatms(
            pdb_path, keep_resnames, output_dir, logger=logger,
        )

        fixer = pdbfixer.PDBFixer(filename=pdb_path)

        #-1--- Choose chains ---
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

        #-2.-- Find missing residues and build a filtered dictionary ---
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

        #-2.1-- Check for unalignable chains and log --
        
        # findMissingResidues() aligns SEQRES against a chain by sliding it
        # across an array spanning the chain's min-to-max PDB residue
        # number - if that span is longer than SEQRES itself (a numbering
        # convention with built-in gaps, e.g. trypsin's chymotrypsinogen-
        # based numbering, or enough insertion codes), the alignment is
        # arithmetically impossible and PDBFixer silently drops the chain
        # from missingResidues entirely. That's indistinguishable from "we
        # checked and nothing's missing" in the log above - flag it here.
        for chain_id, span, seqres_len in utils.unalignable_seqres_chains(fixer):
            logger.warning(
                f"  Chain {chain_id}: PDB-numbering span ({span} positions, "
                f"insertion codes included) exceeds its SEQRES length "
                f"({seqres_len} residues) - PDBFixer cannot align this "
                "chain to SEQRES at all, so 'no missing residues' above "
                "does not mean this chain was actually checked.",
            )

        #-2.2-- Filter out missing residues that won't be filled in (missing_termini + n(missing_internal) > 10) ---

        # Termini are never filled in by addMissingAtoms() - a chain end
        # that isn't SEQRES's actual first/last residue gets capped
        # instead (see below), so there's never anything to model there.
        # Internal gaps are filled only if short enough to guess a
        # conformation for; long gaps are left unresolved rather than
        # modeling in an arbitrary loop.
        for key in list(fixer.missingResidues.keys()):
            chain_idx, index = key
            chain = list(fixer.topology.chains())[chain_idx]
            chain_residue_count = len(list(chain.residues()))
            residue_names = fixer.missingResidues[key]

            if index == 0 or index == chain_residue_count:
                logger.info(
                    f"  Chain {chain.id}: leaving terminal gap of "
                    f"{len(residue_names)} residue(s) unfilled - terminal "
                    "gaps are never modeled in, flagged for capping instead.",
                )           
                del fixer.missingResidues[key]
            elif len(residue_names) >= max_fillable_gap:         
                logger.warning(
                    f"  Chain {chain.id}: internal gap at position {index} "
                    f"is {len(residue_names)} residues long "
                    f"(>= {MAX_FILLABLE_GAP}) - too long to model reliably, "
                    "leaving unfilled rather than guessing a loop conformation.",
                )
                del fixer.missingResidues[key]

        #-2.3-- Decide if termini need capping and flag ---

        # Decided from the chain's current (pre-replaceNonstandardResidues)
        # residue names against raw SEQRES entries, so both sides use the
        # same vocabulary (e.g. a selenomethionine SEQRES entry "MSE"
        # wouldn't yet have been renamed to "MET" in the topology).

        # Converted to plain (chain_id, residue_id) pairs immediately,
        # rather than held as residue objects: replaceNonstandardResidues()
        # rebuilds fixer.topology into a new object when it has anything to
        # replace, which would silently invalidate object-identity
        # comparisons (e.g. `residue in fixer.missingTerminals`) later.
        cap_n_residues, cap_c_residues = utils.chains_needing_caps(fixer)
        cap_n_ids = {(chain_id, r.id) for chain_id, r in cap_n_residues}
        cap_c_ids = {(chain_id, r.id) for chain_id, r in cap_c_residues}
        if cap_n_ids or cap_c_ids:
            logger.info(
                f"  Termini flagged for capping: N={cap_n_ids} C={cap_c_ids}",
            )

        #-3--- Find  and replace nonstandard residues---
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


        #-4--- Find missing atoms ---
        logger.info("Finding and fixing missing atoms...")
        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            for res, atoms in fixer.missingAtoms.items():
                logger.info(
                    f"  PDBFixer missing atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}"
                    f"Missing residues are {fixer.missingResidues.get((res.chain.index, res.index), [])}",
                )
        else:
            logger.info("  PDBFixer: no missing heavy atoms")

        # PDBFixer's missingTerminals defaults to adding OXT to every
        # chain-ending residue, which conflicts with an NME cap applied
        # later - a residue can't be both. Matched by (chain_id, residue_id)
        # rather than object identity, since these residue objects come
        # from the topology as rebuilt by replaceNonstandardResidues().
        for residue in list(fixer.missingTerminals.keys()):
            if (residue.chain.id, residue.id) in cap_c_ids:
                logger.info(f"  Suppressing automatic OXT for chain {residue.chain.id} "
                    f"residue {residue.id}: flagged for NME capping instead",
                )
                del fixer.missingTerminals[residue]

        fixer.addMissingAtoms()

        #-4.1-- Detect internal breaks and flag both sides for capping ---

        # Runs after addMissingAtoms() specifically: a short gap PDBFixer
        # decided to fill in above is now real, bonded residues and
        # correctly won't be flagged here; only a gap still physically
        # absent at this point - either too long to fill (step 2.2) or in
        # a chain unalignable_seqres_chains() already flagged (PDBFixer
        # never even attempted it) - is a genuine break needing capping.
        # See utils.internal_chain_breaks for why this is a separate
        # concern from renumber_chains_sequential() downstream.
        for chain_id, prev_res, next_res in utils.internal_chain_breaks(fixer):
            cap_c_ids.add((chain_id, prev_res.id))
            cap_n_ids.add((chain_id, next_res.id))
            logger.warning(
                f"  Chain {chain_id}: internal break between residue "
                f"{prev_res.id} and {next_res.id} (no C-N bond within "
                "2.0 A) - flagging "
                f"{prev_res.id} for NME and {next_res.id} for ACE capping.",
            )

        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.FIXED,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        #-5--- Write out the list of termini to cap for downstream processing ---
        termini_to_cap = [
            (chain_id, int(residue_id), "N") for chain_id, residue_id in cap_n_ids
        ] + [
            (chain_id, int(residue_id), "C") for chain_id, residue_id in cap_c_ids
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
