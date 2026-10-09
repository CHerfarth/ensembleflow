"""
PDB-gap/capping helpers specific to the fix_pdb step.

Moved here from python/mdflow/utils.py - these are only used by
fix_pdb.py, so they live next to it in this module's resources/ folder.
"""

import os

import openmm
from mdflow.utils import STANDARD_AA, _distance


def strip_hetatm_residue(pdb_path, resname, output_dir):
    """
    Writes a copy of pdb_path with every ATOM/HETATM line for `resname`
    removed, and returns the copy's path. PDBFixer, PROPKA and pdb4amber
    are all built around the 20 standard amino-acid templates and have no
    idea what to do with a small-molecule ligand - the ligand has to be
    kept out of that track entirely and parameterized separately (see the
    ligand_parameterization module), which reads it from the untouched
    PDBType.ORIGINAL file instead.
    """
    stripped_path = os.path.join(output_dir, "_ligand_stripped_input.pdb")
    with open(pdb_path) as f_in, open(stripped_path, "w") as f_out:
        for line in f_in:
            if (
                line.startswith(("ATOM", "HETATM"))
                and len(line) >= 20
                and line[17:20].strip() == resname
            ):
                continue
            f_out.write(line)
    return stripped_path


def strip_unwanted_hetatms(pdb_path, keep_resnames, output_dir, logger=None):
    """
    Writes a copy of pdb_path with every HETATM residue removed whose
    resname isn't in keep_resnames, and returns the copy's path. ATOM
    lines are left untouched.

    Real depositions routinely carry crystallization additives (a
    disulfide, glycerol, PEG, sulfate, DMSO...) that have no residue
    template in ff19SB/GAFF2/tleap's ion library and aren't the ligand
    this run declared via ligand_resname. Left in, tleap builds a
    placeholder unit for them and only fails much later, at the final
    parameter check ("Atom ... does not have a type") - by then it's
    unclear which HETATM caused it. Stripping them here, with each
    removal logged by name, means a real crystallization artifact is
    dropped loudly instead of silently reaching tleap.
    """
    stripped_path = os.path.join(output_dir, "_unwanted_hetatm_stripped.pdb")
    removed = {}
    with open(pdb_path) as f_in, open(stripped_path, "w") as f_out:
        for line in f_in:
            if line.startswith("HETATM") and len(line) >= 20:
                resname = line[17:20].strip()
                if resname not in keep_resnames:
                    removed[resname] = removed.get(resname, 0) + 1
                    continue
            f_out.write(line)

    if removed and logger is not None:
        for resname, count in sorted(removed.items()):
            logger.warning(
                f"  Stripped unrecognized heterogen {resname!r} ({count} "
                "atom(s)) - not a standard residue, water, known ion, or "
                "the declared ligand; treated as a crystallization "
                "artifact with no tleap template.",
            )

    return stripped_path


def chains_needing_caps(fixer):
    """
    Compares each chain's actual first/last present residue directly
    against SEQRES's first/last entry. A mismatch means something is
    missing at that end (whether an artifact, a disordered stretch, or
    anything else) - since terminal gaps are never filled back in (see
    fix_pdb.py), that end is flagged for capping instead. A match means
    nothing is missing there: it's a genuine terminus.

    Deliberately doesn't go through fixer.missingResidues/chainOffset -
    PDBFixer's own SEQRES alignment can fail to populate missingResidues
    for a chain at all (see unalignable_seqres_chains), which would make
    "no entry for this chain" indistinguishable from "checked, nothing
    missing". Comparing the raw first/last residue names directly doesn't
    depend on that alignment succeeding.

    Only polymer chains are considered (skips chains with no standard
    amino acid, e.g. a solvent block sharing a polymer's chain letter -
    see unalignable_seqres_chains for why that matters).

    Returns (cap_n, cap_c), each a list of (chain_id, residue) tuples for
    the chain's actual first/last present residue.
    """
    cap_n, cap_c = [], []

    for chain in fixer.topology.chains():
        residues = list(chain.residues())
        if not residues:
            continue
        if not any(r.name.upper() in STANDARD_AA for r in residues):
            continue
        sequence = next(
            (s for s in fixer.sequences if s.chainId == chain.id),
            None,
        )
        if sequence is None or not sequence.residues:
            continue

        first = residues[0]
        if first.name.upper() != sequence.residues[0].upper():
            cap_n.append((chain.id, first))

        last = residues[-1]
        if last.name.upper() != sequence.residues[-1].upper():
            cap_c.append((chain.id, last))

    return cap_n, cap_c


def chain_seqres_span(chain):
    """
    Replicates the residue-number span PDBFixer's findMissingResidues()
    computes internally (its "chainWithGaps" array) before trying to align
    SEQRES against it: max(id) - min(id) + 1 over the chain's residues,
    with insertion codes "unfolded" the same way PDBFixer's own algorithm
    does - each insertion-coded residue shifts every residue from that
    point on up by one, since PDBFixer's OpenMM-parsed residue.id is just
    the bare number (insertion code stored separately), so two residues
    like "184" and "184A" would otherwise collide on the same id.
    """
    residues = list(chain.residues())
    ids = [int(r.id) for r in residues]
    for i, res in enumerate(residues):
        if res.insertionCode not in ("", " "):
            for j in range(i, len(residues)):
                ids[j] += 1
    return max(ids) - min(ids) + 1


def unalignable_seqres_chains(fixer):
    """
    Flags chains where PDBFixer's findMissingResidues() cannot possibly
    align SEQRES to the structure, because the chain's PDB-numbering span
    (see chain_seqres_span) is longer than SEQRES itself - the length
    PDBFixer slides SEQRES across would be negative, so its alignment loop
    body never executes and the chain is silently dropped from
    self.missingResidues entirely, indistinguishable from a chain that was
    checked and genuinely has nothing missing. This only catches the
    length-mismatch failure mode (e.g. a numbering convention with
    built-in gaps, like trypsin's chymotrypsinogen-based numbering, or
    enough insertion codes to widen the span past SEQRES); a chain whose
    span fits but whose content doesn't actually match SEQRES at any
    offset would fail alignment too and isn't caught by this check.

    Returns a list of (chain_id, span, seqres_length) for flagged chains.
    """
    flagged = []
    for chain in fixer.topology.chains():
        residues = list(chain.residues())
        if not residues:
            continue
        if not any(r.name.upper() in STANDARD_AA for r in residues):
            continue
        sequence = next(
            (s for s in fixer.sequences if s.chainId == chain.id),
            None,
        )
        if sequence is None:
            continue
        span = chain_seqres_span(chain)
        if span > len(sequence.residues):
            flagged.append((chain.id, span, len(sequence.residues)))
    return flagged


def internal_chain_breaks(fixer, gap_distance_cutoff=2.0):
    """
    Finds internal chain breaks that PDBFixer's own missing-residue
    detection can't be trusted to have resolved - either because a
    chain's numbering makes SEQRES alignment impossible in the first
    place (see unalignable_seqres_chains), or because a gap PDBFixer did
    find was deliberately left unfilled for being too long to model
    reliably (see fix_pdb.py's max_fillable_gap). Either way, tleap
    otherwise tries to bond straight across the gap using each flanking
    residue's ordinary mid-chain atoms - geometrically nonsensical, since
    the two residues can be arbitrarily far apart - unless both sides get
    capped (NME before the gap, ACE after) the same way a genuine chain
    terminus already is. This is a different problem from the
    pdb4amber/parmed numbering-driven bonding quirk
    renumber_chains_sequential() works around downstream: that one fires
    on a numbering artifact where the peptide bond is actually intact;
    this one is for tleap building directly off this topology, before
    pdb4amber ever sees it, across a gap that's really not bonded.

    Must be called after fixer.addMissingAtoms(): a short gap PDBFixer
    decided to fill in is real, bonded residues by then and correctly
    won't be flagged; only a gap still physically absent at that point
    (too long to fill, or in a chain PDBFixer never even attempted) shows
    up as a break. Calling this before addMissingAtoms() would flag every
    not-yet-filled gap, fillable ones included.

    Within each chain (only chains with a standard amino acid are
    considered, same filter as chains_needing_caps), walks residues() in
    file order and measures the C-N distance between each consecutive
    pair (ignoring any non-standard residue riding along in the same
    chain object, e.g. a trailing water/ion block - same reasoning as
    chains_needing_caps). A pair further apart than gap_distance_cutoff
    angstroms, or missing either backbone atom, is a real break.

    Returns a list of (chain_id, prev_residue, next_residue) tuples, one
    per internal break found - the caller (fix_pdb.py) turns each into
    two capping instructions.
    """
    breaks = []
    for chain in fixer.topology.chains():
        residues = [r for r in chain.residues() if r.name.upper() in STANDARD_AA]
        prev_res = None
        prev_c = None
        for res in residues:
            c_pos = n_pos = None
            for atom in res.atoms():
                pos = fixer.positions[atom.index].value_in_unit(openmm.unit.angstrom)
                if atom.name == "C":
                    c_pos = tuple(pos)
                elif atom.name == "N":
                    n_pos = tuple(pos)
            if prev_res is not None:
                bonded = (
                    prev_c is not None
                    and n_pos is not None
                    and _distance(prev_c, n_pos) <= gap_distance_cutoff
                )
                if not bonded:
                    breaks.append((chain.id, prev_res, res))
            prev_res, prev_c = res, c_pos
    return breaks
