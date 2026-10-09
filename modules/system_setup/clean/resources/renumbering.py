"""
Residue renumbering helper specific to the clean (renumber_residues) step.

Moved here from python/mdflow/utils.py - it's only used by
renumber_residues.py, so it lives next to it in this module's
resources/ folder.
"""

import os

from mdflow.utils import STANDARD_AA, _distance


def renumber_chains_sequential(
    pdb_path,
    output_path,
    logger=None,
    bond_distance_cutoff=2.0,
):
    """
       Rewrites resSeq/iCode for standard-amino-acid residues so a PDB-
       numbering gap that's actually a pure numbering artifact (the peptide
       bond is intact) becomes consecutive, while a gap that's a genuine
       missing/disordered stretch (no real bond there) keeps its original
       numbering. Writes the result to output_path.

    Blindly closing every numbering gap would be its own bug: a real
       missing loop almost always has a numbering gap too (that's usually
       *why* the deposited numbering has a gap there), and forcing that
       numbering to be consecutive would fool parmed into drawing a
       fictitious peptide bond across a gap that was never physically there
       - a silent, unphysical topology instead of the loud crash this whole
       fix started from. So each gap is checked geometrically before being
       closed: the previous residue's C and this residue's N, read straight
       from the input file's coordinates (before pdb4amber/reduce touch
       anything), have to be within bond_distance_cutoff angstroms - the
       same 2.0 A threshold pdb4amber's own (distance-based, but otherwise
       unrelated) find_gaps() diagnostic uses - for the gap to be treated as
       a numbering artifact and folded away. A pair that fails that check
       (too far apart, or missing a backbone C/N atom to even measure) keeps
       its original numbering, so pdb4amber's own gap detection still sees
       the discontinuity and inserts a TER there, same as it correctly
       should for a real break.

       Only STANDARD_AA residues are touched (mirrors chains_needing_caps/
       unalignable_seqres_chains: a water/ion/hetero residue has no
       head/tail template, so it was never subject to parmed's check and its
       own numbering, gapped or not, is left alone). Each chain's new
       numbering starts at that chain's own first residue's original number,
       so a chain with no artifact gaps is untouched byte-for-byte.

       Note: a genuine break that's correctly left alone here still isn't
       capped (no ACE/NME) by this function - that's a separate, pre-
       existing gap in fix_pdb.py's capping logic (it only looks at each
       chain's overall first/last residue vs SEQRES, never an internal
       break), so a real internal gap will still hit the same tleap "does
       not have a type" failure this whole fix targets, just for the
       legitimate reason this time instead of a numbering artifact.

       Returns the full old->new correspondence for every standard-amino-
       acid residue considered (changed or not - an unaffected residue maps
       to itself, so a downstream consumer doing a lookup never has to
       special-case "missing from the map" as "unchanged"), as a list of
       {"chain", "old_resnum", "old_icode", "new_resnum"} dicts. The caller
       is expected to persist this (e.g. into system_data) if it needs to
       survive past this step. The same mapping is also written as a CSV to
       f"{output_path}.renumber_map.csv" purely for human inspection
       alongside the renumbered PDB.
    """
    with open(pdb_path) as f:
        lines = f.readlines()

    # Pass 1: one entry per residue, in file order, carrying its backbone
    # C and N coordinates (when present) - needed to tell a real break
    # apart from a numbering artifact before any renumbering decision.
    residues = []
    residue_index = {}  # (chain, old_resnum, old_icode) -> index into residues
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
            continue
        if line[17:20].strip() not in STANDARD_AA:
            continue
        chain_id = line[21]
        old_resnum = line[22:26]
        old_icode = line[26]
        key = (chain_id, old_resnum, old_icode)
        if key not in residue_index:
            residue_index[key] = len(residues)
            residues.append(
                {
                    "chain": chain_id,
                    "old_resnum": old_resnum,
                    "old_icode": old_icode,
                    "C": None,
                    "N": None,
                },
            )
        atom_name = line[12:16].strip()
        if atom_name in ("C", "N") and len(line) >= 54:
            try:
                pos = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                pos = None
            if pos is not None:
                residues[residue_index[key]][atom_name] = pos

    # Pass 2: decide each residue's new number, chain by chain. Folding
    # (new = previous_new + 1) happens only when the previous residue's C
    # is within bond_distance_cutoff of this residue's N; otherwise this
    # residue keeps its own original number, deliberately reproducing a
    # numbering discontinuity at a real break.
    prev_by_chain = {}
    breaks = []
    for res in residues:
        chain_id = res["chain"]
        prev = prev_by_chain.get(chain_id)
        if prev is None:
            res["new_resnum"] = int(res["old_resnum"])
        else:
            bonded = (
                prev["C"] is not None
                and res["N"] is not None
                and _distance(prev["C"], res["N"]) <= bond_distance_cutoff
            )
            if bonded:
                res["new_resnum"] = prev["new_resnum"] + 1
            else:
                res["new_resnum"] = int(res["old_resnum"])
                if res["new_resnum"] != prev["new_resnum"] + 1:
                    breaks.append((chain_id, prev, res))
        prev_by_chain[chain_id] = res

    residue_map = {
        (res["chain"], res["old_resnum"], res["old_icode"]): res["new_resnum"]
        for res in residues
    }

    out_lines = []
    for line in lines:
        if (
            line.startswith(("ATOM", "HETATM"))
            and len(line) >= 27
            and line[17:20].strip() in STANDARD_AA
        ):
            new_num = residue_map[(line[21], line[22:26], line[26])]
            line = line[:22] + f"{new_num:>4d}" + " " + line[27:]
        out_lines.append(line)

    with open(output_path, "w") as f:
        f.writelines(out_lines)

    map_path = output_path + ".renumber_map.csv"
    with open(map_path, "w") as f:
        f.write("chain,old_resnum,old_icode,new_resnum\n")
        for res in residues:
            f.write(
                f"{res['chain']},{res['old_resnum'].strip()},"
                f"{res['old_icode'].strip()},{res['new_resnum']}\n",
            )

    changed = [
        res
        for res in residues
        if int(res["old_resnum"]) != res["new_resnum"] or res["old_icode"].strip()
    ]

    if logger is not None:
        if changed:
            by_chain = {}
            for res in changed:
                by_chain.setdefault(res["chain"], []).append(res)
            for chain_id, entries in sorted(by_chain.items()):
                first = entries[0]
                logger.warning(
                    f"  Chain {chain_id}: renumbered {len(entries)} residue(s) "
                    "to close PDB-numbering gap(s)/insertion code(s) confirmed "
                    "to have an intact peptide bond (C-N <= "
                    f"{bond_distance_cutoff} A) - pdb4amber's bond assignment "
                    "requires strictly consecutive residue numbers regardless "
                    "of 3D distance, so a numbering convention with built-in "
                    "gaps (e.g. chymotrypsin's chymotrypsinogen-based "
                    "numbering) or insertion codes gets spuriously split into "
                    "extra TER-delimited fragments otherwise. First affected "
                    f"residue: {first['old_resnum'].strip()}"
                    f"{first['old_icode'].strip()} -> {first['new_resnum']}. "
                    f"Full old->new mapping written to "
                    f"{os.path.basename(map_path)}.",
                )
        else:
            logger.info(
                "  No residue renumbering needed; all chains already sequential.",
            )
        for chain_id, prev, res in breaks:
            logger.info(
                f"  Chain {chain_id}: kept the numbering gap at "
                f"{prev['old_resnum'].strip()} -> "
                f"{res['old_resnum'].strip()}{res['old_icode'].strip()} as-is "
                "- the C-N distance there exceeds the bond cutoff (or a "
                "backbone atom is missing), so this looks like a genuine "
                "missing/disordered stretch rather than a numbering "
                "artifact; pdb4amber will still see this gap and insert a "
                "TER there.",
            )

    return [
        {
            "chain": res["chain"],
            "old_resnum": res["old_resnum"].strip(),
            "old_icode": res["old_icode"].strip(),
            "new_resnum": res["new_resnum"],
        }
        for res in residues
    ]
