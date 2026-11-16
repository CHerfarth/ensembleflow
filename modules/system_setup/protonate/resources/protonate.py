#!/usr/bin/env python3
"""
reduce -FLIP -> PROPKA -> rename every titratable residue -> strip all H.

The residue names carry the protonation decisions through pdb4amber's
renumbering (`clean` runs `pdb4amber --nohyd`), and tleap rebuilds the
hydrogens from the residue templates.

A declared ligand is still in the structure here, so reduce's flips and
PROPKA's pKas account for it; `clean` strips it before pdb4amber.
"""

import logging
import os
import subprocess
import traceback

import propka.run
from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


def is_hydrogen(line):
    # The element column is empty in the relaxed structure; fall back to
    # the atom name (H..., or 1H../2H.. style).
    element = line[76:78].strip() if len(line) >= 78 else ""
    if element:
        return element == "H"
    return line[12:16].strip().lstrip("0123456789").startswith("H")


def strip_hydrogens(lines):
    """Drops every H atom and reduce's USER records."""
    return [
        line
        for line in lines
        if not line.startswith("USER")
        and not (line.startswith(("ATOM", "HETATM")) and is_hydrogen(line))
    ]


def run_reduce(in_path, out_path, logger):
    """reduce -FLIP; its exit code isn't reliable, so check the output."""
    result = subprocess.run(
        ["reduce", "-FLIP", in_path],
        capture_output=True,
        text=True,
    )
    if not any(
        line.startswith("ATOM") and is_hydrogen(line)
        for line in result.stdout.splitlines()
    ):
        raise RuntimeError(
            f"reduce added no hydrogens to {in_path} "
            f"(exit code {result.returncode}):\n{result.stderr[-2000:]}",
        )
    with open(out_path, "w") as f:
        f.write(result.stdout)
    added = [l for l in result.stderr.splitlines() if l.startswith("Added")]
    logger.info(f"  reduce -FLIP: {added[0] if added else 'done'}")
    return result.stdout.splitlines(keepends=True)


# Name a residue must still have before it is renamed to each variant.
PARENT_RESNAME = {
    "HID": "HIS",
    "HIE": "HIS",
    "HIP": "HIS",
    "ASH": "ASP",
    "GLH": "GLU",
    "LYN": "LYS",
    "CYM": "CYS",
}


def check_residue_ids(pdb_lines):
    """
    Raises if an amino-acid residue has an insertion code, or if the same
    chain + number is used by two residues. Renaming is keyed on chain +
    number, so either would let a rename hit the wrong residue (e.g. GLY
    E188A renamed along with LYS E188). renumber_residues.py should have
    removed both.
    """
    seen = set()
    previous = None
    for line in pdb_lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[17:20].strip()
        if name not in utils.PROTEIN_RESNAMES:
            continue
        key = (line[21], int(line[22:26]))
        if line[26] != " ":
            raise ValueError(
                f"{name} {key[0]}{key[1]}{line[26]} has an insertion code; "
                "residues must be renumbered before protonation.",
            )
        if (key, name) != previous:
            if key in seen:
                raise ValueError(
                    f"Residue {key[0]}{key[1]} appears more than once; "
                    "renaming by chain + number would be ambiguous.",
                )
            seen.add(key)
            previous = (key, name)


def residue_label(key, input_ids):
    """'E55', or 'E55 (input E57)' when renumbering changed the number."""
    label = f"{key[0]}{key[1]}"
    original = input_ids.get(key)
    if original is not None and original != str(key[1]):
        label += f" (input {key[0]}{original})"
    return label


def his_tautomers_from_reduce(pdb_lines, input_ids, propka_hip, logger):
    """
    HID/HIE for every HIS, from the ring N reduce put the hydrogen on
    (HD1 -> HID, HE2 -> HIE). If reduce protonated both N or neither,
    defaults to HIE, with a warning unless the residue is in propka_hip
    (PROPKA's HIP overrides this later, so there is no mismatch).
    """
    ring_h = {}
    for line in pdb_lines:
        if line.startswith(("ATOM", "HETATM")) and line[17:20] == "HIS":
            atoms = ring_h.setdefault((line[21], int(line[22:26])), set())
            if line[12:16].strip() in ("HD1", "HE2"):
                atoms.add(line[12:16].strip())

    tautomers = {}
    for key, atoms in ring_h.items():
        if atoms == {"HD1"}:
            tautomers[key] = "HID"
        elif atoms == {"HE2"}:
            tautomers[key] = "HIE"
        else:
            tautomers[key] = "HIE"
            if key not in propka_hip:
                logger.warning(
                    f"  reduce put {'both' if atoms else 'no'} ring H on HIS "
                    f"{residue_label(key, input_ids)} but PROPKA says neutral; "
                    "using HIE",
                )
    return tautomers


def assign_protonation_states(pdb_path, pH, margin, input_ids, logger):
    """
    Runs PROPKA on the structure and returns
      variants: {(chain_id, res_num): variant_name} for non-default states
      pkas:     {(chain_id, res_num): (res_name, pKa)} for every titratable
                residue (HIS/ASP/GLU/LYS/CYS), for the QC record.
    PROPKA's report is written next to pdb_path (<stem>.pka).

    For HIS, PROPKA only decides HIP; the neutral tautomer (HID/HIE) comes
    from reduce, see his_tautomers_from_reduce().

    Titratable residues handled:
      HIS : HIP (both ring N protonated, +1) if pKa > pH
      ASP : ASH (protonated, neutral) if pKa > pH + margin
      GLU : GLH (protonated, neutral) if pKa > pH + margin
      LYS : LYN (deprotonated, neutral) if pKa < pH - margin
      CYS : CYM (deprotonated, thiolate) if pKa < pH - margin

    PROPKA's error is ~1 pKa unit (worse for buried residues), so ASP/GLU/
    LYS/CYS only leave their standard state when the pKa is clearly past
    the pH. Any titratable residue with a pKa within the margin of the pH
    is logged as a warning, whatever it was assigned.
    """
    mol = propka.run.single(pdb_path, optargs=["--quiet"], write_pka=False)
    mol.write_pka(filename=os.path.splitext(pdb_path)[0] + ".pka")
    conformations = mol.conformations
    conformation = conformations.get("", next(iter(conformations.values())))

    variants = {}
    pkas = {}

    for group in conformation.groups:
        if not hasattr(group, "pka_value") or group.pka_value is None:
            continue

        chain = group.atom.chain_id
        res_id = group.atom.res_num
        res_name = group.residue_type
        pka = group.pka_value

        if res_name in ("HIS", "ASP", "GLU", "LYS", "CYS"):
            pkas[(chain, res_id)] = (res_name, pka)
        label = residue_label((chain, res_id), input_ids)

        variant = None
        if res_name == "HIS" and pka > pH:
            variant = "HIP"
        elif res_name == "ASP" and pka > pH + margin:
            variant = "ASH"
        elif res_name == "GLU" and pka > pH + margin:
            variant = "GLH"
        elif res_name == "LYS" and pka < pH - margin:
            variant = "LYN"
        elif res_name == "CYS" and pka < pH - margin:
            variant = "CYM"

        if res_name in ("HIS", "ASP", "GLU", "LYS", "CYS") and abs(pka - pH) < margin:
            if variant:
                assigned = variant
            elif res_name == "HIS":
                assigned = "neutral, HID/HIE from reduce"
            else:
                assigned = "standard state"
            logger.warning(
                f"  check {res_name} {label}: pKa={pka:.2f} is within "
                f"{margin} of pH {pH} (assigned {assigned})",
            )

        if variant is not None:
            variants[(chain, res_id)] = variant
            logger.info(
                f"  PROPKA: {res_name} {label} pKa={pka:.2f} → {variant}",
            )

    logger.info(f"PROPKA assigned {len(variants)} non-default protonation states")
    return variants, pkas

# Zn-coordinating atom -> (protonation state, cutoff in A). The bound
# atom can't carry an H: a Cys SG on a Zn is a thiolate (Zn-S ~2.3 A), and
# a His ring N on a Zn leaves the H on the other ring N (Zn-N ~2.0-2.1 A).
ZN_LIGAND_STATES = {
    ("CYS", "SG"): ("CYM", 2.6),
    ("HIS", "ND1"): ("HIE", 2.5),
    ("HIS", "NE2"): ("HID", 2.5), 
}


def zinc_ligand_states(pdb_lines):
    """
    {(chain, resnum): (resname, state, atom, distance)} for every CYS/HIS
    coordinating a Zn, with the protonation state that coordination
    forces. These override PROPKA and reduce, which don't model the bond:
    PROPKA sees Zn only as a +2 charge and treats the S around it as
    H-bonded acids sharing one proton (1YCS: Cys176 -1.94, Cys238 9.69,
    Cys242 19.17), and reduce occasionally puts the His H on the bound N.
    A HIS with both ring N on a Zn is skipped (left to reduce/PROPKA).
    """
    zincs, atoms = [], {}
    for line in pdb_lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        resname = line[17:20].strip()
        name = line[12:16].strip()
        if resname == "ZN":
            zincs.append(xyz)
        elif (resname, name) in ZN_LIGAND_STATES:
            # a list per atom, so every altloc position is checked
            key = (line[21], int(line[22:26]))
            atoms.setdefault(key, {}).setdefault((resname, name), []).append(xyz)

    states = {}
    for key, residue_atoms in atoms.items():
        bound = []
        for (resname, name), positions in residue_atoms.items():
            state, cutoff = ZN_LIGAND_STATES[(resname, name)]
            d = min(
                (utils._distance(p, zn) for p in positions for zn in zincs),
                default=None,
            )
            if d is not None and d < cutoff:
                bound.append((resname, state, name, d))
        if len(bound) == 1:
            states[key] = bound[0]
    return states


def apply_renaming(pdb_text, propka_variants, logger):
    """
    Rewrites residue names in ATOM/HETATM records (columns 17-20) according to
    propka_variants: {(chain_id, res_num): variant_name}.

    Every HIS gets a name here (HIE/HID/HIP), plus ASP→ASH, GLU→GLH,
    LYS→LYN, CYS→CYM.

    Raises if a residue doesn't currently have the expected name (e.g. a
    LYN decision landing on a SER), or if a decision matched no residue.
    """
    if not propka_variants:
        return pdb_text

    renamed = set()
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
                old_name = line[17:20].strip()
                if old_name != PARENT_RESNAME[new_name]:
                    raise ValueError(
                        f"Residue {key[0]}{key[1]} is {old_name}, cannot "
                        f"rename it to {new_name} (expected "
                        f"{PARENT_RESNAME[new_name]}).",
                    )
                line = line[:17] + f"{new_name:<3s}" + line[20:]
                renamed.add(key)
        out_lines.append(line)

    missing = sorted(set(propka_variants) - renamed)
    if missing:
        raise ValueError(
            f"Protonation decisions for {missing} matched no residue in the structure.",
        )
    return "".join(out_lines)


def protonate(system_dir, output_dir, config):
    """ """
    setup_cfg = config["system_setup"]

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        renumbered_pdb_filepath = utils.get_pdb_filepath(system_dir, PDBType.RENUMBERED)
        target_pH = setup_cfg.get("protonation_pH", 7.4)
        pka_margin = setup_cfg.get("protonation_pka_margin", 1.0)

        # Residue numbers before renumber_residues.py, for logs and QC.
        system_data = dict(utils.get_system_data(system_dir))
        input_ids = {
            (e["chain"], e["new_resnum"]): f"{e['old_resnum']}{e['old_icode']}"
            for e in system_data["residue_renumber_map"]
        }

        # reduce keeps any H already in the file; start from heavy atoms.
        with open(renumbered_pdb_filepath) as f:
            heavy_lines = strip_hydrogens(f.readlines())
        heavy_path = os.path.join(output_dir, "reduce_input.pdb")
        with open(heavy_path, "w") as f:
            f.writelines(heavy_lines)

        reduce_path = utils.get_pdb_filepath(output_dir, PDBType.REDUCE_FLIP)
        reduce_lines = run_reduce(heavy_path, reduce_path, logger)
        os.remove(heavy_path)
        check_residue_ids(reduce_lines)

        logger.info(
            f"Running PROPKA at pH {target_pH}, pKa margin {pka_margin} "
            "(on the reduce -FLIP output)...",
        )
        protonation_variants, pkas = assign_protonation_states(
            reduce_path,
            target_pH,
            pka_margin,
            input_ids,
            logger,
        )

        # Every HIS needs an explicit name: plain HIS silently becomes HIE
        # in ff19SB, and pdb4amber --nohyd can't tell HID from HIE. HIP
        # from PROPKA overrides reduce's neutral tautomer.
        propka_hip = {k for k, v in protonation_variants.items() if v == "HIP"}
        variants = his_tautomers_from_reduce(
            reduce_lines,
            input_ids,
            propka_hip,
            logger,
        )
        variants.update(protonation_variants)

        # Zn-coordinating Cys/His: overrides PROPKA and reduce.
        zn_bound = zinc_ligand_states(reduce_lines)
        for key, (resname, state, atom, dist) in sorted(zn_bound.items()):
            before = variants.get(key, resname)
            pka = pkas.get(key, (None, None))[1]
            pka_text = f"{pka:.2f}" if pka is not None else "n/a"
            logger.info(
                f"  Zn-bound: {resname} {residue_label(key, input_ids)} "
                f"({atom}-Zn {dist:.2f} A) -> {state} "
                f"(was {before}, PROPKA pKa={pka_text})",
            )
            variants[key] = state

        for key, variant in sorted(variants.items()):
            if variant in ("HID", "HIE") and key not in zn_bound:
                logger.info(
                    f"  reduce: HIS {residue_label(key, input_ids)} → {variant}",
                )

        # Rename, then strip every H: tleap builds the hydrogens from the
        # residue templates, and never removes extra ones. Written as
        # text - reading it back with OpenMM's PDBFile would turn
        # ASH/GLH/HID/HIE back into standard names.
        renamed_pdb_text = apply_renaming(
            "".join(reduce_lines),
            variants,
            logger,
        )
        out_lines = strip_hydrogens(renamed_pdb_text.splitlines(keepends=True))
        with open(utils.get_pdb_filepath(output_dir, PDBType.PROPKA), "w") as f:
            f.writelines(out_lines)

        # One record per titratable residue, for QC after the run.
        states = []
        for key in sorted(set(pkas) | set(variants)):
            res_name, pka = pkas.get(key, (PARENT_RESNAME.get(variants.get(key)), None))
            states.append(
                {
                    "chain": key[0],
                    "resnum": key[1],
                    "input_resnum": input_ids.get(key),
                    "resname": res_name,
                    "pka": pka,
                    "assigned": variants.get(key, res_name),
                    "near_cutoff": pka is not None
                    and abs(pka - target_pH) < pka_margin,
                },
            )
        system_data["protonation_states"] = states
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())
        raise

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class Protonation(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.RENUMBERED,
        )

    def run(self, system_dir, output_dir, config, args):
        protonate(system_dir, output_dir, config)
        logger.info("Protonation complete.")


if __name__ == "__main__":
    Protonation().execute()
