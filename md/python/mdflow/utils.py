import os
import biskit as B
import biskit.dock
import pickle
import traceback
import tempfile


def load_single_model(model_path):
    try:
        return B.PDBModel(model_path)
    except Exception as e:
        print(f"Failed to load {model_path}: {e}")
        traceback.print_exc()
        raise


def load_single_complex(complex_path):
    try:
        with open(complex_path, "rb") as f:
            complex = pickle.load(f)
        return complex
    except Exception as e:
        print(f"Failed to load {complex_path}: {e}")
        traceback.print_exc()
        raise


def clean_pdb(pdb_file):
    with open(pdb_file, "r") as f_in:
        relevant = [
            ln
            for ln in f_in
            if ln.startswith(("ATOM", "HETATM", "MODEL", "TER", "END"))
        ]
    with open(pdb_file, "w") as f_out:
        f_out.writelines(relevant)


def load_single_complex_from_pdb(path, receptor_chains, ligand_chains, clean=True):
    model = B.PDBModel(path)
    model.report()
    print("HIHIHAHA")
    # Note: cleaning is disabled, since this is already done in process_inputs.py
    cleaner = B.PDBCleaner(model)
    model = cleaner.process(amber=True)
    correct_capping = False
    if clean:
        try:
            capped_model = cleaner.capTerminals(auto=True, breaks=True)
            model = capped_model
            correct_capping = True
        except Exception as e:
            print(f"Warning: capping terminals failed for {path}: {e}")

    # turn into complexes
    receptor = model.takeChains(receptor_chains)
    ligand = model.takeChains(ligand_chains)
    cmplx = B.dock.Complex(rec_model=receptor, lig_model=ligand)
    cmplx.info["correct_capping"] = correct_capping

    return cmplx


def pr_relax(pdb_file, relaxed_pdb_path):
    import pyrosetta as pr
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover
    from pyrosetta.rosetta.protocols.relax import FastRelax

    pr.init()
    pose = pr.pose_from_pdb(pdb_file)
    start_pose = pose.clone()

    mm = MoveMap()
    mm.set_chi(True)
    mm.set_bb(True)
    mm.set_jump(False)

    fr = FastRelax()
    fr.set_scorefxn(pr.get_fa_scorefxn())
    fr.set_movemap(mm)
    fr.max_iter(200)
    fr.min_type("lbfgs_armijo_nonmonotone")
    fr.constrain_relax_to_start_coords(True)
    fr.apply(pose)

    # Align to starting pose (chain 1 by index)
    aln = AlignChainMover()
    aln.source_chain(0)
    aln.target_chain(0)
    aln.pose(start_pose)
    aln.apply(pose)

    # copy B factors
    for resid in range(1, pose.total_residue() + 1):
        if pose.residue(resid).is_protein():
            b = start_pose.pdb_info().bfactor(resid, 1)
            for atom_id in range(1, pose.residue(resid).natoms() + 1):
                pose.pdb_info().bfactor(resid, atom_id, b)

    pose.dump_pdb(relaxed_pdb_path)
    clean_pdb(relaxed_pdb_path)


def relax_complex(cmplx):
    print("Relaxing with PyRosetta:", cmplx.info["binder_id"])
    with tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as tmp:
        tmp_path = tmp.name
    # cmplx.info['model'].writePdb(tmp_path)
    cmplx.model().writePdb(tmp_path)
    pr_relax(tmp_path, tmp_path)
    relaxed_cmplx = load_single_complex_from_pdb(tmp_path)
    data = cmplx.info
    for key, value in data.items():
        relaxed_cmplx.info[key] = value

    try:
        os.remove(tmp_path)
    except Exception:
        pass

    relaxed_cmplx.info["relaxed"] = True

    return relaxed_cmplx


def get_complex_files(dir):
    """
    Load complex list from dir
    """
    # get all complexes in dataset
    files = [
        os.path.join(dir, fname)
        for fname in os.listdir(dir)
        if fname.endswith(".cmplx")
    ]

    return files


def save_complex(complex, output_file):
    # os.makedirs(os.path.dirname(output_file), exist_ok=True)
    with open(output_file, "wb") as f:
        pickle.dump(complex, f)


def save_complex_list(complex, output_file):
    """
    Save all biskit models to the specified output directory.
    Each model is saved with its name attribute.
    """
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    with open(output_file, "wb") as f:
        pickle.dump(complex, f)


def find_and_replace(infile, outfile, placeholder, replacement):
    """
    Reads an input file, replaces all instances of a placeholder with a new value,
    and writes the result to an output file.
    """
    try:
        # We must convert the replacement value to a string before writing
        replacement_str = str(replacement)

        # 'with open' handles opening and closing the file automatically
        with open(infile, "r") as f:
            file_content = f.read()  # Read the entire file into a string

        # The .replace() method finds all instances and replaces them
        modified_content = file_content.replace(placeholder, replacement_str)

        # 'w' mode means 'write', which creates the file or overwrites it
        with open(outfile, "w") as f:
            f.write(modified_content)

    except FileNotFoundError:
        print(f"Error: The file '{infile}' was not found.")
        print(
            f"Please make sure '{infile}' exists in the same directory as this script."
        )
    except Exception as e:
        print(f"An unexpected error occurred: {e}")
