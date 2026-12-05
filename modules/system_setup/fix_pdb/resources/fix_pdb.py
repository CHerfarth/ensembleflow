#!/usr/bin/env python3
import logging
import traceback

import pdb_fixing
import pdbfixer
from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)

MAX_FILLABLE_GAP = 10


def fix(system_dir, output_dir, config):
    """ """
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        logger.info("PDBFixing")
        system_data = utils.get_system_data(system_dir)
        pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)

        # The ligand stays in through reduce and PROPKA so binding-site
        # residues are protonated with it present; clean strips it right
        # before pdb4amber, and tleap loads the separately parameterized copy.
        keep_resnames = (
            utils.PROTEIN_RESNAMES | utils.WATER_RESNAMES | utils.KNOWN_IONS
        )
        ligand_resname = system_data.get("ligand_resname")
        if ligand_resname:
            keep_resnames = keep_resnames | {ligand_resname}
            logger.info(
                f"Keeping ligand residue {ligand_resname!r} through protonation; "
                "it is stripped before pdb4amber",
            )
        hetatm_keys = pdb_fixing.hetatm_residue_keys(pdb_path)

        fixer = pdbfixer.PDBFixer(filename=pdb_path)

        # -1--- Choose chains ---
        system_data = utils.get_system_data(system_dir)
        keep_chains = set(system_data.get("receptor_chains") or []) | set(
            system_data.get("ligand_chains") or [],
        )
        if keep_chains:
            all_chain_ids = {chain.id for chain in fixer.topology.chains()}
            # A requested chain that isn't in the structure means a typo or
            # a mis-parsed chain field; carrying on would silently drop it
            # (or every chain), and the empty structure only fails later.
            missing_chain_ids = sorted(keep_chains - all_chain_ids)
            if missing_chain_ids:
                raise ValueError(
                    f"Requested chain(s) {missing_chain_ids} not found in "
                    f"structure; available chains: {sorted(all_chain_ids)}",
                )
            remove_chain_ids = sorted(all_chain_ids - keep_chains)
            if remove_chain_ids:
                logger.info(
                    f"Keeping chains {sorted(keep_chains)}; removing "
                    f"{remove_chain_ids}",
                )
                fixer.removeChains(chainIds=remove_chain_ids)
            else:
                logger.info(
                    f"All chains already within {sorted(keep_chains)}; "
                    "nothing to remove",
                )
        else:
            logger.info(
                "No receptor_chains/ligand_chains specified; keeping all chains",
            )

        # -2.-- Find missing residues and build a filtered dictionary ---
        logger.info("Finding and fixing missing residues...")
        fixer.findMissingResidues()
        if fixer.missingResidues:
            for (chain_idx, res_idx), residues in fixer.missingResidues.items():
                chain_id = list(fixer.topology.chains())[chain_idx].id
                logger.info(
                    f"  PDBFixer missing residues: chain {chain_id} insert "
                    f"at pos {res_idx}: {residues}",
                )
        else:
            logger.info("  PDBFixer: no missing residues")

        # -2.1-- Check for unalignable chains and log --
        for chain_id, span, seqres_len in pdb_fixing.unalignable_seqres_chains(fixer):
            logger.warning(
                f"  Chain {chain_id}: PDB-numbering span ({span} positions, "
                f"insertion codes included) exceeds its SEQRES length "
                f"({seqres_len} residues) - PDBFixer cannot align this "
                "chain to SEQRES at all, so 'no missing residues' above "
                "does not mean this chain was actually checked.",
            )

        # -2.2-- Filter out missing residues that won't be filled in
        # Terminal gaps are remembered so chains_needing_caps can cap them
        # even when the end residue's name happens to match SEQRES.
        terminal_gaps = set()
        for key in list(fixer.missingResidues.keys()):
            chain_idx, index = key
            chain = list(fixer.topology.chains())[chain_idx]
            chain_residue_count = len(list(chain.residues()))
            residue_names = fixer.missingResidues[key]

            if index == 0 or index == chain_residue_count:
                terminal_gaps.add((chain.id, "N" if index == 0 else "C"))
                logger.info(
                    f"  Chain {chain.id}: leaving terminal gap of "
                    f"{len(residue_names)} residue(s) unfilled - terminal "
                    "gaps are never modeled in, flagged for capping instead.",
                )
                del fixer.missingResidues[key]
            elif len(residue_names) >= MAX_FILLABLE_GAP:
                logger.warning(
                    f"  Chain {chain.id}: internal gap at position {index} "
                    f"is {len(residue_names)} residues long "
                    f"(>= {MAX_FILLABLE_GAP}) - too long to model reliably, "
                    "leaving unfilled rather than guessing a loop conformation.",
                )
                del fixer.missingResidues[key]

        # -2.3-- Decide if termini need capping and flag ---
        cap_n_residues, cap_c_residues = pdb_fixing.chains_needing_caps(
            fixer,
            terminal_gaps,
        )
        cap_n_ids = {(chain_id, r.id) for chain_id, r in cap_n_residues}
        cap_c_ids = {(chain_id, r.id) for chain_id, r in cap_c_residues}
        if cap_n_ids or cap_c_ids:
            logger.info(
                f"  Termini flagged for capping: N={cap_n_ids} C={cap_c_ids}",
            )

        # -3--- Find  and replace nonstandard residues---
        # Heterogens are still present here: modified residues (MSE, SEP,
        # PCA, MODRES-declared M3L...) are HETATM records too, and PDBFixer
        # can only convert the ones it still sees.
        logger.info("Finding and fixing nonstandard residues/atoms...")
        fixer.findNonstandardResidues()
        # PDBFixer would turn SEP/TPO/PTR back into SER/THR/TYR, silently
        # dropping the phosphate; keep them for leaprc.phosaa19SB instead.
        # PDBFixer has no template for them, so a phosphate atom missing
        # from the deposition is rebuilt by tleap, not here.
        for res, _ in fixer.nonstandardResidues:
            if res.name in utils.PHOSPHO_AA:
                logger.info(
                    f"  Keeping phosphorylated residue {res.name} {res.id} "
                    f"chain {res.chain.id} (parameterized by phosaa19SB)",
                )
        fixer.nonstandardResidues = [
            (res, std_name)
            for res, std_name in fixer.nonstandardResidues
            if res.name not in utils.PHOSPHO_AA
        ]
        if fixer.nonstandardResidues:
            for res, std_name in fixer.nonstandardResidues:
                logger.info(
                    f"  PDBFixer nonstandard residue: {res.name} {res.id} "
                    f"chain {res.chain.id} → replaced with {std_name}",
                )
        else:
            logger.info("  PDBFixer: no nonstandard residues")
        fixer.replaceNonstandardResidues()

        # -4--- Find missing atoms ---
        logger.info("Finding and fixing missing atoms...")
        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            for res, atoms in fixer.missingAtoms.items():
                logger.info(
                    f"  PDBFixer missing atoms: {res.name} {res.id} chain "
                    f"{res.chain.id}: {list(atoms)}"
                    f"Missing residues are "
                    f"{fixer.missingResidues.get((res.chain.index, res.index), [])}",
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
                logger.info(
                    f"  Suppressing automatic OXT for chain {residue.chain.id} "
                    f"residue {residue.id}: flagged for NME capping instead",
                )
                del fixer.missingTerminals[residue]

        fixer.addMissingAtoms()

        # -4.0-- Remove leftover heterogens (additives, unknown ligands) ---
        # Last, so PDBFixer's gap and conversion steps above saw the deposited
        # structure intact - see remove_unwanted_heterogens.
        pdb_fixing.remove_unwanted_heterogens(
            fixer,
            hetatm_keys,
            keep_resnames,
            logger=logger,
        )

        # -4.1-- Detect internal breaks and flag both sides for capping ---
        for chain_id, prev_res, next_res in pdb_fixing.internal_chain_breaks(fixer):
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

        termini_to_cap = [
            (chain_id, int(residue_id), "N") for chain_id, residue_id in cap_n_ids
        ] + [(chain_id, int(residue_id), "C") for chain_id, residue_id in cap_c_ids]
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


class FixPDB(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.ORIGINAL,
        )

    def run(self, system_dir, output_dir, config, args):
        fix(system_dir, output_dir, config)
        logger.info("PDB Fixing complete.")


if __name__ == "__main__":
    FixPDB().execute()
