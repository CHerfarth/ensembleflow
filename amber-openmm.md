##### motto: overcome garbage in - garbage out by understanding what goes in and what comes out
#### The steps to be taken before running simulations
- Adding hydrogens 
    Why do we have to add hydrogens? 
    PDB files come without hydrogens added (yes 0 hydrogens- check your pdb files).  standard X-ray crystallography almost never resolves hydrogen positions directly, because hydrogen has only one electron and produces electron density far too weak to see at typical protein crystal resolutions (you generally need sub-1.2 Å "atomic resolution" data, or neutron diffraction, to actually observe H atoms experimentally — the overwhelming majority of PDB depositions don't have that). AlphaFold2 models inherit this same convention since they're trained on exactly this heavy-atom-only experimental data. Thus the hydrogens should be added. 
    
    This is mostly an easy task: for every heavy atom, look up how many H's it should have given its chemical identity (from a residue template — Rosetta's own internal library, or Amber's ff19SB residue templates via tleap), and place each one at the geometrically determined position relative to its neighbors. 
    *But* ambiguity comes in two conditions: 
    - *Rotatable groups* — hydroxyl (Ser/Thr/Tyr –OH), thiol (Cys –SH), methyl (–CH3) groups can spin freely around their bond axis, so "where exactly" is a rotamer choice, not a fixed geometric fact. This is exactly where reduce's H-bond-network optimization adds value over tleap's naive default rotamer.
    - *Protonation-state-dependent count* — does this His get 1 or 2 ring hydrogens? Does this Asp get 0 or 1 carboxylate hydrogens? That's the actual pKa/tautomer decision (PROPKA/reduce's job) — separate from the geometric placement itself. Most of the time in neutral pH this really shouldn't change any residues protonation state (buna bak tekrardan).

    - Know the protonation states. A good check is to check that after reduce your pdb does not contain any HIS (all should be at least HIE in the neutral state! )
    - Flipping is encoded by the switch of atomic coordinates 

- N,C TERMINI 
    - Biology: ACE and NME (?)

- Ensure no crystalization artifacts (one biomolecule, correct chain selection, other PDB artifacts) 


- Determine protonation by: 
    a. pKA
    b. Geometry (hydrogen network)


##### IMPLEMENTATION 
1. pKA determination and residue assigning
- *Using Propka*: 
    - Why Propka? 
    - What does it do? Merely determines pKA of residues 
    - How to implement? Determine pKa with Propka, create a variant dictionary for titratable residues and assign the right residue variant name based on the pH of the system vs pKa. 
    - At what stage does it come? 
        Before pdb4amber(reduce) and tleap (hydrogen addition)
        *Rosetta*: if running rosetta fast relax, for instance for AF/modelled/de novo systems, **then make sure to strip hydrogens added by Rosetta fist!** - since both propka and reduce make their optimizations based on the dehydrogenated protein state (verify this)
    - This should not change anything most of the time, since the pH is neutral so most of the residues are in their protonated state by default (raik'in dedigine bak!)
2. Modelled system relexation:
    -*Rosetta fast relax* (optional, for modelled systems)
    - Important to remember that fastrelax adds hydrogens (according to rosetta's dictionary), so strip hdydrogens for downstream reduce to be safe.
3. Hydrogen network optimization
    question: is it important that reduce has dehydrogenated input(?)
    -  *PDB4Amber and reduce*:
        - Hydrogens are added to the system with tleap, for this purpose we can chose to either strip or not strip hydrogens after reduce (both would work).
4. N and C termini capping   
5. Assignign disulfide bonds 
6. Adding hydrogens to the system 
    *tLeap*
  - Although reduce does add hydrogens, tleap adds too (if any are missing by that point). You can choose to strip hydrogens after running reduce (pdb4amber function supports it).
7. Solvation 
    *tLeap*
    - Inputting the correct ionic stregnth

#### Simualation 
- Switching from and amber system to openMM objects
- amber files 
    - prmtop 
    - inpcrd -> also has the box vectors!
- openmm object: topology, positions, system 
    - openmm starts a simulation using a system object and an integrator
- you need to build an openmm system after loading amber files
- chk file: system is a static definition, while chk is the dynamic state's snapshot.  positions, velocities, box vectors, and the integrator's internal state (e.g. the Langevin integrator's RNG state) — enough to resume exactly, bit-for-bit, where you left off. Unlike a PDB (3-decimal-precision positions, no velocities), a checkpoint captures full simulation state.
    The critical part: a checkpoint is not self-contained. It doesn't carry particle count, bonds, or force definitions — it's just "particle 0 is at (x,y,z) with velocity (vx,vy,vz)," "particle 1 is at...," etc., in whatever order the System had when it was saved. Loading a checkpoint requires first rebuilding a Simulation whose System has the exact same particle count and ordering as the one that produced it — otherwise loadCheckpoint either errors or silently misapplies state to the wrong atoms.
    - So the split is: inpcrd/prmtop give you the initial solvated state and the permanent physics (built once, in system_setup, never changes again) — while checkpoints carry the evolving dynamical state (position/velocity/box at the end of minimization, then end of equilibration, then end of production) across process boundaries where nothing else survives. You need both: prmtop to rebuild an identical System skeleton each stage, and the checkpoint to drop the real physical state onto it.

#### Post simulation 