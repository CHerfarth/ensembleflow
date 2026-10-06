# System Setup QC Report: 1BRS (barnase–barstar)

**Run:** `1brs_systemsetup_06.10/` (pipeline run 2026-10-05, branch `ligand_parameterization_wip`)
**Inputs reviewed:** `log.log`, `reduce_info.log`, stage PDBs `00`–`07`, `system.prmtop`
**System:** barnase (chain A) + barstar (chain D), ff19SB / OPC, pH 7.4

> **Numbering note:** pdb4amber renumbers residues. In output files, chain A = 1–109 (ACE = 1, so original barnase residue *n* is output *n* − 1) and chain D = 110–198 (original barstar residue *n* is output *n* + 109).

---

## Overall

The system builds, tleap reports 0 errors, and minimisation converges. However, it is **not ready for production MD**. Barstar's rebuilt loop (Glu64–Asn65) has wrong stereochemistry, and minimisation locked that error in.

---

## 🔴 Big mistakes (must fix)

### 1. Barstar loop Glu64–Asn65 built wrong, then made permanent by minimisation

- PDBFixer filled the 2-residue internal gap (REMARK 465: D64, D65) with distorted geometry.

  | Angle (`01_post_pdb_fixer`) | Value | Expected |
  |---|---|---|
  | C–N–CA (63→64) | 83° | ~120° |
  | CA–C–N (64→65) | 158° | ~117° |
  | CA–C–N (65→66) | 80° | ~117° |
  | C–N–CA (65→66) | 161° | ~120° |

- Reduce flagged it independently. It skipped H atoms because atoms were within bonding distance:
  ```
  SKIPPED H( D 174 ASN H ): D 174 ASN N  bonds- D 175 GLY N   (H bumps)
  SKIPPED H( D 175 GLY H ): D 175 GLY N  bonds- D 174 ASN N   (H bumps)
  SKIPPED H( D 177 GLU H ): D 177 GLU N  bonds- D 174 ASN OD1 (H bumps)
  ```
- After minimisation (`07_energy_minimized.pdb`):
  - **Glu64 and Asn65 are D-amino acids.** Asn65 was already inverted in the PDBFixer output; Glu64 was nearly flat there and flipped during minimisation.
  - **The Asn65–Gly66 peptide bond is cis.** It was trans before minimisation.
- MD at 300 K will not reverse a chirality inversion or a cis bond, so every frame from this system carries the error.
- **Root cause:** FastRelax is turned off (`run_fastrelax: false`), and nothing checks geometry after `fix_pdb`.

### 2. Rebuilt side chain of barstar Gln61 sits inside the backbone

- PDBFixer added the missing CG/CD/OE1/NE2 atoms. OE1 ends up **1.52 Å** from the Gln58 backbone O.
- This is reduce's worst clash in the structure: `D 170 GLN amide: bump=-23.360 … BADBUMP`.
- It is right next to the bad loop from issue 1.

### 3. Crystal waters kept and overlapping modelled atoms

- All 222 crystal waters from chains A/D are kept. `fix_pdb.py:49` exempts water from stripping.
- Two of them sit on atoms the pipeline added:

  | Water | Overlaps | Distance |
  |---|---|---|
  | HOH 123 | Glu64 backbone C (inside the built loop) | 1.02 Å |
  | HOH 244 | ACE carbonyl O (where the missing Gln2 would be) | 1.22 Å |

- These waters probably pushed PDBFixer into building the bad loop. Together with issues 1 and 2, they explain the **initial energy of 6.1×10⁸ kJ/mol**.

---

## 🟡 Wrong or worth fixing (not fatal)

| # | Issue | Effect |
|---|---|---|
| 4 | **His102's charge is decided by hydrogen-bond geometry only.** PROPKA skips His (`protonation.py`), and reduce scores only sterics and H-bonds | Reduce picked HIE (score 7.08, NE2-H → barstar Asp39 at 2.8 Å). It fits the geometry, but this is the catalytic His next to Asp39 at the interface. Its charge affects binding and should be decided on purpose |
| 5 | Clashes reduce couldn't resolve: barnase Lys38 (bump −16.5), barstar Asn6 vs Arg54 H (1.18 Å, −7.4), His18 HE2 1.56 Å from HOH 260 (−4.1) | Minimisation cleaned them up. A sign the input has rough spots |
| 6 | tleap `check` warnings are switched off ("Ignoring the warnings from Unit Checking") | Close contacts like the ones above aren't reported |
| 7 | pdb4amber's gap list is false alarms caused by the ACE cap: it pairs C(i) with N(i+2) because ACE has no N | Real gaps would be lost in the noise |
| 8 | Ions placed with `addions`: Na⁺ 5.5–11 Å from the protein, Cl⁻ 9–15 Å | Ions start in layers around the protein instead of randomly. Equilibration fixes this |
| 9 | Logging: "Missing residues are []" glued onto the missing-atoms lines (`fix_pdb.py:180`); filled loops not logged; duplicate log lines; `*.log` in `.gitignore`, so logs aren't kept with the results | Makes runs harder to check |

---

## 🟢 What's right

- **Chains:** A and D kept (one complex out of the three copies in the crystal).
- **Termini:** missing barnase Ala1/Gln2 → ACE cap, correctly not modelled. tleap ends are correct: chain A ends in `CARG`; chain D has `NLYS` / `CSER`.
- **Connectivity:** every peptide bond is 1.31–1.40 Å. Native **cis Tyr47–Pro48** in barstar is kept.
- **Protonation (PROPKA, pH 7.4):** no shifted pKa values. Asp (13) / Glu (14) are charged, Lys (14) / Arg (9) protonated, Tyr (10) neutral. No LYN/CYM, so `fix_titratable_hydrogens` correctly did nothing.
- **Reduce:** it worked. It completed normally, and pdb4amber's "non-zero exit status" is not a failure here. It added 1546 H and adjusted 51 groups, with full Asn/Gln/His flip and tautomer scoring. HIP was considered and rejected. All three His are HIE (barnase His18 and His102, barstar His17), consistent with their surroundings.
- **Charge and ions:** net charge −5 (side chains −4, chain ends −1) → 5 Na⁺, then 52 Na⁺/Cl⁻ pairs ≈ 0.15 M. Neutral system.
- **tleap:** 0 errors. The 674 added atoms are fully accounted for: 222 waters × (2 H + 1 OPC virtual site) = 666, plus 8 H that reduce skipped.
- **Box and minimisation:** OPC, 15 Å padding (88.2 × 81.5 × 79.7 Å), energy 6.1×10⁸ → −9.3×10⁵ kJ/mol, coordinates inside the box.

---

## What to address, in order

1. **Remove crystal waters near added atoms** (or all crystal waters) **before PDBFixer**, for example any water within ~2.5 Å of an added residue or cap.
2. **Re-run and check the loop** (barstar 63–66 and Gln61). If it's still bad, turn on FastRelax or rebuild that loop separately.
3. **Add a geometry check** after `fix_pdb` and after minimisation. Stop the run on:
   - D-amino acids,
   - non-proline cis peptide bonds,
   - heavy atoms closer than ~1.5 Å.
4. **Decide His102's charge on purpose:** use the PROPKA pKa for His (HIP if pKa > pH), or set it by hand for this system.
5. Smaller cleanups: keep `reduce_info.log` and `leap.log` with the results, and fix the logging problems in #9.
