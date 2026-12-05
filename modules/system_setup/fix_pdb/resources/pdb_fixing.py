"""
PDB-gap/capping helpers specific to the fix_pdb step.

Moved here from python/mdflow/utils.py - these are only used by
fix_pdb.py, so they live next to it in this module's resources/ folder.
"""

import openmm
import openmm.app
from mdflow.utils import PHOSPHO_AA, PROTEIN_RESNAMES, _distance


def hetatm_residue_keys(pdb_path):
    """
    (chain_id, resSeq, insertion_code) of every residue pdb_path writes as
    HETATM records - the only residues remove_unwanted_heterogens may
    delete, so ATOM-record residues are never touched.
    """
    keys = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM") and len(line) >= 27:
                keys.add((line[21], line[22:26].strip(), line[26].strip()))
    return keys


def remove_unwanted_heterogens(fixer, hetatm_keys, keep_resnames, logger=None):
    """
    Deletes from fixer every HETATM-record residue (see hetatm_residue_keys)
    whose current name isn't in keep_resnames, and returns the deleted
    residues.

    Real depositions routinely carry crystallization additives (glycerol,
    PEG, sulfate, DMSO...) that have no residue template in
    ff19SB/GAFF2/tleap's ion library and aren't the ligand this run
    declared via ligand_resname. Left in, tleap builds a placeholder unit
    for them and only fails much later, at the final parameter check
    ("Atom ... does not have a type") - by then it's unclear which HETATM
    caused it. Removing them here, each logged by name, drops a real
    crystallization artifact loudly instead of letting it reach tleap.

    Must run after PDBFixer's own steps (findMissingResidues ...
    addMissingAtoms). Modified residues (MSE, SEP, PCA, MODRES-declared
    M3L...) are HETATM records too: removed before conversion, they become
    SEQRES gaps that PDBFixer remodels from scratch, or crashes on when it
    has no template for the name. By the time this runs, the convertible
    ones carry their standard name and only the leftovers are removed.
    Running it between those steps doesn't work either: findMissingResidues
    aligns chains to SEQRES by exact residue name (an already-converted
    MET no longer matches SEQRES's MSE, so the whole chain silently gets
    no gaps), and its results are keyed by chain/residue index, which
    deleting residues would shift.
    """
    to_delete = [
        residue
        for residue in fixer.topology.residues()
        if (residue.chain.id, residue.id, residue.insertionCode.strip())
        in hetatm_keys
        and residue.name not in keep_resnames
    ]
    if not to_delete:
        return []

    removed = {}
    for residue in to_delete:
        removed[residue.name] = removed.get(residue.name, 0) + 1
        chain_residues = list(residue.chain.residues())
        i = chain_residues.index(residue)
        if any(r.name in PROTEIN_RESNAMES for r in chain_residues[:i]) and any(
            r.name in PROTEIN_RESNAMES for r in chain_residues[i + 1 :]
        ):
            if logger is not None:
                logger.warning(
                    f"  Removing {residue.name} {residue.id} from inside "
                    f"protein chain {residue.chain.id} - a modified residue "
                    "PDBFixer could not convert (no substitution table "
                    "entry or MODRES record). This leaves a chain break, "
                    "which gets capped.",
                )

    if logger is not None:
        for resname, count in sorted(removed.items()):
            logger.warning(
                f"  Removed unrecognized heterogen {resname!r} ({count} "
                "residue(s)) - not a protein residue, water, known ion, or "
                "the declared ligand; treated as a crystallization "
                "artifact with no tleap template.",
            )

    modeller = openmm.app.Modeller(fixer.topology, fixer.positions)
    modeller.delete(to_delete)
    fixer.topology = modeller.topology
    fixer.positions = modeller.positions
    return to_delete


def chains_needing_caps(fixer, terminal_gaps=()):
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

    The name comparison alone misses an end whose first missing SEQRES
    residue happens to share its name with the first present residue
    (1YCS chain B: SEQRES starts PRO 291, structure starts PRO 327, 36
    residues missing). So terminal_gaps - the ends where PDBFixer's own
    alignment did find missing residues, as a set of (chain_id, "N"|"C") -
    is unioned in. Either signal is enough to cap that end.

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
        if not any(r.name.upper() in PROTEIN_RESNAMES for r in residues):
            continue
        sequence = next(
            (s for s in fixer.sequences if s.chainId == chain.id),
            None,
        )
        if sequence is None or not sequence.residues:
            continue

        # phosaa19SB has no N-/C-terminal variants of SEP/TPO/PTR, so a
        # phospho residue at a genuine terminus is capped too.
        first = residues[0]
        if (
            (chain.id, "N") in terminal_gaps
            or first.name.upper() != sequence.residues[0].upper()
            or first.name.upper() in PHOSPHO_AA
        ):
            cap_n.append((chain.id, first))

        last = residues[-1]
        if (
            (chain.id, "C") in terminal_gaps
            or last.name.upper() != sequence.residues[-1].upper()
            or last.name.upper() in PHOSPHO_AA
        ):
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
        if not any(r.name.upper() in PROTEIN_RESNAMES for r in residues):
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
        residues = [r for r in chain.residues() if r.name.upper() in PROTEIN_RESNAMES]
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
