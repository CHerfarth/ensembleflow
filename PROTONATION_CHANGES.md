# Protonation step redesign: changes and decisions

Branch `ligand_parameterization_wip`, 8–10 October 2026.
Commits: `02f109b`, `dc8669f`, then the five rebuild steps `2609ce7` → `8fff83e`,
and the merge of PR #2 in `6203cdc`.

## 1. Summary

Protonation states are now decided **before** pdb4amber and carried through as
**residue names**. The hydrogens come from tleap's residue templates.

```
03_post_fast_relax
  → renumber_residues.py   → 04a_renumbered      (close numbering-only gaps, drop insertion codes)
  → strip H, reduce -FLIP  → 04b_reduce_flip     (H added, Asn/Gln/His flips; + 04b_reduce_flip.pka)
  → PROPKA on 04b          → pKa per residue
  → decide + rename        → HIE/HID/HIP, ASH, GLH, LYN, CYM
  → strip all H            → 04c_post_propka
  → pdb4amber --nohyd      → 05_pdb4amber        (renumbers from 1, finds S–S → CYX)
  → tleap (ff19SB)         builds every H from the residue name
```

The old route ran PROPKA on the relaxed structure, renamed only ASH/GLH, ran
`pdb4amber --reduce`, and then repaired LYN/CYM hydrogens with
`fix_titratable_hydrogens.py`, which had to translate PROPKA's residue numbers
through two renumberings. That script, the number translation and the
pdb4amber renumbering map are gone.

## 2. Flow, step by step

Three Nextflow processes in `modules/system_setup/main.nf` are involved:
`protonate` (renumbering + protonation), `clean` (pdb4amber) and `solvate`
(tleap). Each step lists where it happens, the function that does it, what
goes in and out, and why it is there.

### Process `protonate`, part 1: `renumber_residues.py`

**Step 1. Renumber residues**
- Function: `renumber()` → `utils.renumber_chains_sequential()`
- In: `03_post_fast_relax.pdb` → Out: `04a_renumbered.pdb`, `system_data["residue_renumber_map"]`
- Logic: for each chain, if the previous residue's C and this residue's N are
  within 2.0 Å (a real peptide bond), number this residue consecutively;
  otherwise keep its original number (a real gap). Insertion codes are dropped.
  The old → new mapping is saved for later steps.
- Why: makes chain + number a unique key for renaming, and stops pdb4amber
  from inserting TER records at gaps that are only in the numbering.

### Process `protonate`, part 2: `protonation.py`, function `protonate()`

**Step 2. Read settings and the renumbering map**
- Reads `protonation_pH` (7.4) and `protonation_pka_margin` (1.0) from `conf/md.yaml`.
- Builds `input_ids` {(chain, new number): original number} from
  `residue_renumber_map`; used only by `residue_label()` for logs and QC.

**Step 3. Remove any existing hydrogens**
- Function: `strip_hydrogens()` (uses `is_hydrogen()`)
- In: `04a_renumbered.pdb` → Out: temporary `reduce_input.pdb`
- Why: reduce keeps hydrogens that are already present; starting from heavy
  atoms means reduce makes every hydrogen decision itself.

**Step 4. Add hydrogens and optimise flips with reduce**
- Function: `run_reduce()` (runs `reduce -FLIP`)
- Out: `04b_reduce_flip.pdb` (also kept in memory as `reduce_lines`)
- Logic: reduce adds all hydrogens and flips Asn/Gln/His side chains where
  that improves hydrogen bonding. It does **not** rename residues: a His is
  still `HIS`, but carries an H on either ND1 (HD1) or NE2 (HE2). Raises if no
  hydrogens were added.

**Step 5. Check residue IDs**
- Function: `check_residue_ids()`
- Logic: stops if any amino acid still has an insertion code, or if a chain +
  number is used by two residues.
- Why: every later decision is keyed by chain + number; this guarantees the
  key points to exactly one residue.

**Step 6. Run PROPKA and decide charge states**
- Function: `assign_protonation_states()`
- In: `04b_reduce_flip.pdb` → Out: `04b_reduce_flip.pka`, `variants`, `pkas`
- Logic, per titratable residue:
  - HIS: **HIP** if pKa > pH
  - ASP: **ASH** if pKa > pH + margin; GLU: **GLH** if pKa > pH + margin
  - LYS: **LYN** if pKa < pH − margin; CYS: **CYM** if pKa < pH − margin
  - anything with |pKa − pH| < margin is logged as a `check ...` warning
- PROPKA ignores the hydrogens but does see reduce's flipped side chains.
  Nothing is renamed here; the result is a list of decisions.

**Step 7. Decide the histidine tautomers**
- Function: `his_tautomers_from_reduce()`
- In: `reduce_lines` → Out: {His: HID or HIE}
- Logic: HD1 only → HID; HE2 only → HIE; both or neither → HIE + warning.
- Why: PROPKA says whether a His is charged, not which nitrogen keeps the
  hydrogen when it is neutral; reduce chose that from the hydrogen-bond network.

**Step 8. Combine the decisions**
- In `protonate()`: start from reduce's HID/HIE for every His, then
  `variants.update(...)` with PROPKA's decisions, so HIP replaces HID/HIE and
  ASH/GLH/LYN/CYM are added. Every His now has an explicit name.

**Step 9. Rename**
- Function: `apply_renaming()` (checks against `PARENT_RESNAME`)
- Logic: rewrites the residue name on every atom of each decided residue.
  Stops if the residue's current name isn't the expected parent (e.g. LYN on a
  LEU) or if a decision matched no residue.
- This is the only place residue names change.

**Step 10. Strip all hydrogens and write the result**
- Function: `strip_hydrogens()`
- Out: `04c_post_propka.pdb` (renamed, no hydrogens), written as plain text
- Why: tleap adds missing atoms but never removes extra ones, so it must get
  heavy atoms only and build hydrogens from the residue names. Writing as text
  (not through OpenMM) keeps ASH/GLH/HID/HIE names intact.
- Reduce's hydrogens are removed only here, after step 7 has read them.

**Step 11. Save the QC record**
- In `protonate()`: one record per titratable residue in
  `system_data["protonation_states"]` (chain, number, input number, residue,
  pKa, assigned name, near_cutoff).

### Process `clean`: pdb4amber

**Step 12. pdb4amber**
- Command: `pdb4amber -i 04c_post_propka.pdb -o 05_pdb4amber.pdb --nohyd`
- Logic: renumbers all residues from 1 (keeps chains), inserts TER at real
  chain breaks, renames disulfide Cys to CYX and records the S–S bonds,
  leaves our HID/HIE/HIP/ASH/GLH/LYN/CYM names unchanged (they're only listed
  in `05_pdb4amber_nonprot.pdb`).
- Why the names matter here: the renumbering would break any number-based
  lookup, but names survive it.

### Process `solvate`: tleap

**Step 13. Build the topology**
- Script: `prepare_tleap.py` loads `PDBType.PDB4AMBER` (`05_pdb4amber.pdb`)
  with ff19SB + OPC.
- Logic: tleap reads each residue name and adds the hydrogens its template
  calls for (e.g. HID gets HD1, LYN gets HZ2/HZ3, CYM gets no HG), then
  solvates and adds ions.

### Where each decision is made

| Decision | Made by | Step |
|---|---|---|
| Which residues are bonded / real gaps | `renumber_chains_sequential` | 1 |
| Side-chain flips (Asn/Gln/His) | reduce | 4 |
| His charged (HIP) or neutral | PROPKA, `assign_protonation_states` | 6 |
| HID vs HIE | reduce's H position, `his_tautomers_from_reduce` | 7 |
| ASH / GLH / LYN / CYM | PROPKA + margin, `assign_protonation_states` | 6 |
| Disulfides (CYX) | pdb4amber | 12 |
| Hydrogen positions in the final model | tleap templates | 13 |

## 3. Problems found in the old route

| Problem | Consequence |
|---|---|
| pdb4amber renumbers every residue from 1 (keeps chains) | PROPKA's `(chain, resnum)` keys no longer matched `05_reduced` (e.g. 1BRS chain D: 1 → 110) |
| `fix_titratable_hydrogens` dropped the last Lys H (`h_indices[-1]` = HZ3) | ff19SB's LYN template has HZ2/HZ3 → tleap error "HZ1 does not have a type" (introduced in `dae6876`) |
| NME methyl carbon named `CH3` in `cap_termini.py` | ff19SB loads `aminoct12.lib`, whose NME is `N H C H1 H2 H3`; `CH3` is the `.redq` naming |
| Plain `HIS` reaching tleap | ff19SB maps HIS → HIE silently |
| pdb4amber names HIS only from its H atoms | with `--nohyd` the H are gone first, so HIS stays HIS |
| `reduce` run on already-renamed residues builds wrong H | HID/ASH get none, HIP lacks H/HD1, GLH gets a bogus `HCA`, LYN gets HZ1–3; extra H are fatal in tleap (it adds missing atoms, never removes extra ones) |
| Numbering gaps without real chain breaks | pdb4amber puts a TER there → artificial charged termini, no error (9 in 2PTC) |
| Insertion codes + renaming by chain/number | renaming LYS E188 also renamed GLY E188A in 2PTC; tleap built it silently |
| OpenMM `PDBFile` round-trip in the old `protonation.py` | OpenMM converts ASH/GLH/HID/HIE back to ASP/GLU/HIS on reading: ASH/GLH decisions were silently lost |
| All exceptions caught in `protonation.py` | failures were logged and the run continued |

## 4. Decisions

1. **Strip route instead of keeping reduce's hydrogens.** Residue names survive
   pdb4amber's renumbering; atom-level hydrogen fixes don't. Renaming plus
   template rebuilding needs no per-atom edits and no number translation.
2. **Renumber before reduce/PROPKA.** Numbering gaps are closed and insertion
   codes removed first, so chain + number is a unique key and no artificial
   breaks appear.
3. **reduce and PROPKA both see standard names.** Neither renames anything;
   reduce only adds H, PROPKA only reports pKa. All renaming happens in one pass
   at the end.
4. **Histidine.** PROPKA decides charged vs neutral: **HIP if pKa > pH** (no
   margin). For neutral His, reduce's hydrogen decides the tautomer:
   HD1 → **HID**, HE2 → **HIE**. If reduce put H on both N or neither, HIE is
   used with a warning. Every His gets an explicit name.
5. **pKa margin for Asp/Glu/Lys/Cys** (`protonation_pka_margin`, default 1.0).
   ASH/GLH need pKa > pH + margin; LYN/CYM need pKa < pH − margin.
   Reasons: PROPKA's typical error is ~1 pKa unit (Olsson et al. 2011),
   measured pKa values in folded proteins sit close to the model values
   (Grimsley et al. 2009), and a wrongly removed charge disturbs salt bridges
   more than a borderline residue left charged. This is a conservative
   heuristic, not a published standard: setting the margin to 0 gives the
   standard "pKa vs pH" rule.
6. **Near-cut-off warnings.** Every His/Asp/Glu/Lys/Cys whose pKa is within the
   margin of the pH is logged, whatever it was assigned, for manual inspection.
7. **Disulfides.** pdb4amber renames bonded Cys to CYX and writes the S–S
   bonds. PROPKA gives disulfide Cys a pKa of 99.99, so they can't become CYM.
8. **Fail loudly.** Insertion codes, duplicate residue numbers, a rename onto
   the wrong residue type, a decision that matches no residue, or a reduce run
   that adds no H all stop the run. Errors in `protonation.py` and
   `renumber_residues.py` are re-raised.
9. **Not done (deliberately):** per-residue overrides in the config (kept on
   branch `strip-route-full` for reference), ligand-aware PROPKA (deferred).

## 5. Functions in `modules/system_setup/protonate/resources/protonate.py`

| Function | Purpose |
|---|---|
| `is_hydrogen(line)` | True for H atoms; uses the element column, falls back to the atom name (the relaxed structure has no element column). |
| `strip_hydrogens(lines)` | Removes every H atom and reduce's `USER` lines. Used before reduce (start from heavy atoms) and on the final file. |
| `run_reduce(in_path, out_path, logger)` | Runs `reduce -FLIP`, writes `04b_reduce_flip.pdb`, raises if no H were added (reduce's exit code isn't reliable). |
| `PARENT_RESNAME` | Name each variant must come from: HID/HIE/HIP ← HIS, ASH ← ASP, GLH ← GLU, LYN ← LYS, CYM ← CYS. |
| `check_residue_ids(pdb_lines)` | Raises on insertion codes or a chain + number used by two residues (standard amino acids only). |
| `residue_label(key, input_ids)` | Log label: `E55`, or `E55 (input E57)` when renumbering changed the number. |
| `his_tautomers_from_reduce(pdb_lines, input_ids, logger)` | HID/HIE for every His from reduce's HD1/HE2. |
| `assign_protonation_states(pdb_path, pH, margin, input_ids, logger)` | Runs PROPKA, writes `<stem>.pka`, applies the rules in §4, logs decisions and near-cut-off warnings. Returns `(variants, pkas)`. |
| `apply_renaming(pdb_text, propka_variants, logger)` | Renames residues; raises if the current name isn't the expected parent or a decision matched nothing. |
| `protonate(system_dir, output_dir, config)` | Runs the whole step (§2), writes `04c_post_propka.pdb` and `system_data["protonation_states"]`. |

`protonate()` combines the decisions as: reduce's HID/HIE for every His, then
PROPKA's HIP/ASH/GLH/LYN/CYM on top (`variants.update(...)`).

## 6. Other files

| File | Change |
|---|---|
| `modules/system_setup/main.nf` | `protonate` runs `renumber_residues.py` then `protonation.py`; `clean` only runs `pdb4amber -i 04c_post_propka.pdb -o 05_pdb4amber.pdb --nohyd` |
| `renumber_residues.py` | Reads `03_post_fast_relax` (was the PROPKA output); re-raises errors |
| `python/mdflow/filenames.py` | `RENUMBERED = 04a_renumbered`, `REDUCE_FLIP = 04b_reduce_flip`, `PROPKA = 04c_post_propka`, `PDB4AMBER = 05_pdb4amber` (was `REDUCED = 05_reduced`); `PDB4AMBER_RENUM` removed |
| `prepare_tleap.py`, `minimize_energy.py` | Use `PDBType.PDB4AMBER` |
| `python/mdflow/utils.py` | Removed `load_pdb4amber_renum_map`, `translate_propka_keys`, `fix_titratable_hydrogens` and their constants |
| `fix_titratable_hydrogens.py` | Deleted |
| `cap_termini.py` | NME atoms `["N", "C"]` (was `["N", "CH3"]`); ACE keeps `CH3` |
| `conf/md.yaml` | `protonation_pka_margin: 1.0` |

## 7. Outputs

- `04b_reduce_flip.pdb` and `04b_reduce_flip.pka`: reduce output and PROPKA
  report (the `.pka` stays in the `protonate` step's work folder; later steps
  copy only `.pdb` files).
- `04c_post_propka.pdb`: renamed, no hydrogens.
- `system_data["protonation_states"]` (replaces `propka_variants`): one record
  per titratable residue, carried through to the results folder:
  ```
  {'chain': 'E', 'resnum': 55, 'input_resnum': '57', 'resname': 'HIS',
   'pka': 6.90, 'assigned': 'HID', 'near_cutoff': True}
  ```
- Log lines, e.g.
  ```
  reduce: HIS E55 (input E57) → HID
  check HIS E55 (input E57): pKa=6.90 is within 1.0 of pH 7.4 (assigned neutral, HID/HIE from reduce)
  check LYS A16: pKa=6.89 is within 1.0 of pH 7.4 (assigned standard state)
  ```

## 8. Testing

Test structures: 1BRS (barnase–barstar), 2OOB (NME caps), 2PTC
(trypsin–BPTI: 9 disulfides, Ca²⁺, insertion codes, chymotrypsin numbering),
1E96 (Rac1–p67phox with GTP/Mg²⁺, 10 free Cys).

**Every residue variant built at least once with 0 tleap errors:** HIE, HID,
HIP, ASH, GLH, LYN, CYM, CYX, ACE/NME caps, Ca²⁺, Mg²⁺, GTP. Extra pH runs were
used to force variants: 1BRS at pH 4.0 (3 HIP, 4 ASH, 12 GLH: −5 → +14),
2PTC at 10.5 (12 LYN), 1E96 at 10.5 (LYN and CYM).

**Final Nextflow runs** (`results_final_test/`, then `results_merge_test/`
after merging PR #2; all 53 tasks succeeded, minimization completed):

| System | Solute charge | His | Flagged near cut-off |
|---|---|---|---|
| 1BRS | −5 | 3 HIE | GLU A73 (6.83) |
| 2OOB | −2 | B68 HID | — |
| 2PTC | +14 | E57 HID, E40/E91 HIE; 18 CYX | HIS E57 (6.90) |
| 1E96 | +3 (protein +5, Mg²⁺ +2, GTP −4) | A103/B36/B69 HID, A104/B156 HIE | LYS A16 (6.89), HIS A104 (6.85) |

With the margin, 1E96 LYS A16 stays charged; with `protonation_pka_margin: 0`
it becomes LYN, as in the old pipeline (see §10).

**Safety checks tested:** 2PTC with renumbering skipped stops with
"GLY E184A has an insertion code"; a LYN decision on LEU A929 and a decision
for a non-existent residue both stop with clear errors.

## 9. Open issues

1. **Ligand-aware PROPKA.** PROPKA runs without the ligand. 1E96 LYS A16
   (P-loop): pKa 12.05 with GTP/Mg²⁺, 8.67 without on the crystal structure,
   6.89 in the pipeline. The margin keeps it charged, but binding-site residues
   in general are exposed to this.
2. **1BRS is not reproducible run to run:** PDBFixer rebuilds missing atoms
   (e.g. GLN D58, the D64–D65 loop) slightly differently each time, changing
   box size and water count. The D64–D65 loop geometry is also poor
   (D65 N–D66 N 1.43 Å).
3. **reduce flip-flag warnings** (His ring orientation marked C = clashes or
   X = uncertain, e.g. 1BRS A18, 1E96 A103/B36) are not logged; about 10 lines
   to add.
4. **`.pka` report** doesn't reach the results folder.
5. Per-residue **overrides** in the config, if a system ever needs them.
6. Stale mentions of the removed fix script in `prepare_glycans.py` comments
   and an old copy of the renaming function in `temp.py`.

## 10. References

- Olsson, Søndergaard, Rostkowski & Jensen, *J. Chem. Theory Comput.* 2011, 7, 525–537 (PROPKA3).
- Søndergaard, Olsson, Rostkowski & Jensen, *J. Chem. Theory Comput.* 2011, 7, 2284–2295 (PROPKA3.1, ligands and coupling).
- Grimsley, Scholtz & Pace, *Protein Science* 2009, 18, 247–251 (measured pK values in folded proteins).
- Isom, García-Moreno et al., *PNAS* (internal Lys residues in staphylococcal nuclease; large real shifts exist).
- "Comparative Performance of High-Throughput Methods for Protein pKa Predictions", 2023 (fast predictors vs a null model).
