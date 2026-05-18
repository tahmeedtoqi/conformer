import os, sys, subprocess, tempfile, pickle, time, shutil
import multiprocessing
from pathlib import Path
import numpy as np
import pandas as pd
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import PandasTools
from rdkit.Chem.rdMolDescriptors import CalcMolFormula


SDF_PATH = r"./nmrshiftdb2withsignals.sd"   # ← EDIT THIS
CACHE_OUT = r"./xtb_conformer_cache.pkl"    # ← EDIT THIS

FALLBACK_CACHE = None  

# xTB settings
XTB_TIMEOUT  = 120   # seconds per molecule before fallback
XTB_THREADS  = 1     # xTB threads per call (parallelism is across molecules, not within)

# use all the cores 
N_WORKERS = max(1, min(6, multiprocessing.cpu_count() - 1))

RANDOM_SEED = 42

def find_xtb_binary():
    """
    Searches common install locations on Windows.
    conda install -c conda-forge xtb  puts it in the conda env Scripts/ or bin/.
    """
    candidates = [
        shutil.which("xtb"),                                      # on PATH (best case)
        shutil.which("xtb.exe"),
        str(Path(sys.prefix) / "Scripts" / "xtb.exe"),           # conda env Scripts/
        str(Path(sys.prefix) / "bin"     / "xtb.exe"),           # conda env bin/
        str(Path(sys.prefix) / "Library" / "bin" / "xtb.exe"),   # conda Windows layout
        r"C:\ProgramData\miniconda3\Scripts\xtb.exe",
        r"C:\ProgramData\anaconda3\Scripts\xtb.exe",
        r"C:\Users\{}\miniconda3\Scripts\xtb.exe".format(os.environ.get("USERNAME", "")),
        r"C:\Users\{}\anaconda3\Scripts\xtb.exe".format(os.environ.get("USERNAME", "")),
    ]
    for c in candidates:
        if c and Path(c).is_file():
            return str(c)
    return None


def check_xtb(binary):
    try:
        r = subprocess.run([binary, "--version"], capture_output=True,
                           text=True, timeout=10,
                           encoding="utf-8", errors="replace")
        if r.returncode == 0:
            ver = r.stdout.strip().split("\n")[0]
            print(f"  ✓ xTB found : {ver}")
            print(f"  ✓ Binary    : {binary}")
            return True
    except Exception:
        pass
    return False


def extract_sdf_conformer(mol_raw):
    """
    NMRShiftDB2 SD entries already carry 3D coords.
    We keep the heavy-atom geometry, add H, then relax only the H positions
    with MMFF (50 steps, heavy atoms fixed). This gives xTB a better start
    than running ETKDGv3 from scratch.
    Returns (mol_h, success).
    """
    try:
        if mol_raw.GetNumConformers() == 0:
            return None, False

        pos_orig = mol_raw.GetConformer(0).GetPositions()
        n_heavy  = mol_raw.GetNumAtoms()
        mol_h    = Chem.AddHs(mol_raw)

        params = AllChem.ETKDGv3()
        params.randomSeed           = RANDOM_SEED
        params.enforceChirality     = True
        params.useSmallRingTorsions = True
        if AllChem.EmbedMolecule(mol_h, params) == -1:
            return mol_h, False
        conf = mol_h.GetConformer(0)
        for i in range(n_heavy):
            conf.SetAtomPosition(i, tuple(float(v) for v in pos_orig[i]))

        ff = AllChem.MMFFGetMoleculeForceField(
            mol_h,
            AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s"),
            confId=0,
        )
        if ff is not None:
            for i in range(n_heavy):
                ff.AddFixedPoint(i)
            ff.Minimize(maxIts=50)

        return mol_h, True
    except Exception:
        return None, False


def embed_mmff(mol_raw):
    """Fresh ETKDGv3 + MMFF94s embed (used if SDF has no conformer)."""
    try:
        mol_h  = Chem.AddHs(mol_raw)
        params = AllChem.ETKDGv3()
        params.randomSeed           = RANDOM_SEED
        params.enforceChirality     = True
        params.useSmallRingTorsions = True
        if AllChem.EmbedMolecule(mol_h, params) == -1:
            return mol_h, False
        ff = AllChem.MMFFGetMoleculeForceField(
            mol_h,
            AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s"),
            confId=0,
        )
        if ff is not None:
            ff.Minimize(maxIts=200)
        return mol_h, True
    except Exception:
        try:
            return Chem.AddHs(mol_raw), False
        except Exception:
            return None, False

def mol_to_xyz(mol_h, path):
    try:
        pos   = mol_h.GetConformer(0).GetPositions()
        atoms = [mol_h.GetAtomWithIdx(i).GetSymbol()
                 for i in range(mol_h.GetNumAtoms())]
        with open(path, "w") as f:
            f.write(f"{len(atoms)}\n")
            f.write("ShiftGATv3 xTB pipeline\n")
            for sym, (x, y, z) in zip(atoms, pos):
                f.write(f"{sym:4s}  {x:14.8f}  {y:14.8f}  {z:14.8f}\n")
        return True
    except Exception:
        return False

def run_xtb(xyz_path, work_dir, xtb_binary, charge=0, uhf=0):
    cmd = [
        xtb_binary,
        str(xyz_path),
        "--opt",
        "--gfn", "2",
        "--chrg", str(charge),
        "--uhf",  str(uhf),
        "--T",    str(XTB_THREADS),
        "--namespace", "xtb",
    ]
    try:
        r = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=XTB_TIMEOUT,
            cwd=str(work_dir),
            encoding="utf-8",
            errors="replace",
        )
        opt = Path(work_dir) / "xtbopt.xyz"
        if r.returncode == 0 and opt.exists():
            return True, str(opt)
        return False, None
    except subprocess.TimeoutExpired:
        return False, None
    except Exception:
        return False, None


def parse_xtb_xyz(path):
    try:
        lines = Path(path).read_text().splitlines()
        n     = int(lines[0].strip())
        coords = []
        for line in lines[2:2+n]:
            parts = line.split()
            coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
        return np.array(coords)
    except Exception:
        return None


def update_mol_coords(mol_h, new_coords):
    try:
        if new_coords.shape[0] != mol_h.GetNumAtoms():
            return False
        conf = mol_h.GetConformer(0)
        for i, (x, y, z) in enumerate(new_coords):
            conf.SetAtomPosition(i, (float(x), float(y), float(z)))
        return True
    except Exception:
        return False


_XTB_BINARY_GLOBAL = None

def pool_init(xtb_bin):
    global _XTB_BINARY_GLOBAL
    _XTB_BINARY_GLOBAL = xtb_bin


def process_one(args):
    """
    Returns (df_index, mol_h_final, source_tag).
    source_tag ∈ {"xtb", "sdf_start", "mmff94s", "no_conformer"}
    """
    df_index, mol_raw, fallback_mol_h = args

    # Stage A — get starting geometry
    if fallback_mol_h is not None and fallback_mol_h.GetNumConformers() > 0:
        mol_h, ok = fallback_mol_h, True
        source    = "mmff94s"
    elif mol_raw is not None and mol_raw.GetNumConformers() > 0:
        mol_h, ok = extract_sdf_conformer(mol_raw)
        source    = "sdf_start" if ok else "no_conformer"
    else:
        mol_h, ok = embed_mmff(mol_raw)
        source    = "mmff94s" if ok else "no_conformer"

    if not ok or mol_h is None:
        return df_index, mol_h, "no_conformer"

    # Stages B–D — xTB optimisation
    with tempfile.TemporaryDirectory(prefix=f"xtb_{df_index}_") as work_dir:
        xyz = Path(work_dir) / "mol.xyz"
        if not mol_to_xyz(mol_h, xyz):
            return df_index, mol_h, source

        charge = sum(a.GetFormalCharge() for a in mol_h.GetAtoms())
        uhf    = sum(a.GetNumRadicalElectrons() for a in mol_h.GetAtoms())
        ok_xtb, opt_xyz = run_xtb(xyz, work_dir, _XTB_BINARY_GLOBAL,
                                  charge=charge, uhf=uhf)

        if not ok_xtb:
            return df_index, mol_h, source   # fallback: keep MMFF/SDF geometry

        new_coords = parse_xtb_xyz(opt_xyz)
        if new_coords is None or not update_mol_coords(mol_h, new_coords):
            return df_index, mol_h, source

    return df_index, mol_h, "xtb"


def parse_nmr_string(s):
    if pd.isna(s) or str(s) == "":
        return None
    out = []
    for sig in str(s).split("|"):
        parts = sig.split(";")
        if len(parts) >= 3:
            try:
                out.append((int(parts[2]), float(parts[0])))
            except ValueError:
                pass
    return out or None


def load_sdf(sdf_path):
    print(f"  Loading: {sdf_path}")
    df = PandasTools.LoadSDF(str(sdf_path), embedProps=True, molColName="Molecule")
    df["Formula"]   = df["Molecule"].apply(
        lambda m: CalcMolFormula(m) if m is not None else None)
    df["parsed_1h"] = df["Spectrum 1H 0"].apply(parse_nmr_string)
    df_clean = df.dropna(subset=["parsed_1h"]).reset_index(drop=True)
    print(f"  {len(df_clean)} molecules with valid ¹H spectra")
    return df_clean


def build_cache(df_clean, fallback_cache, xtb_binary, out_path):
    print(f"\n{'═'*65}")
    print(f"  xTB CONFORMER CACHE  —  LOCAL BUILD")
    print(f"  Molecules : {len(df_clean)}")
    print(f"  Workers   : {N_WORKERS}  (Windows spawn pool)")
    print(f"  xTB       : {xtb_binary}")
    print(f"  Output    : {out_path}")
    print(f"{'═'*65}\n")

    if Path(out_path).exists():
        print("  Cache already exists. Delete it to rebuild.")
        return

    tasks = [
        (df_idx, row["Molecule"], fallback_cache.get(df_idx))
        for df_idx, row in df_clean.iterrows()
    ]

    cache = {}
    stats = {"xtb": 0, "sdf_start": 0, "mmff94s": 0, "no_conformer": 0}
    t0    = time.time()

    # Windows: must use initializer to pass XTB_BINARY into worker processes
    # because globals don't transfer across spawn boundaries.
    with multiprocessing.Pool(
            processes=N_WORKERS,
            initializer=pool_init,
            initargs=(xtb_binary,)) as pool:

        with tqdm(total=len(tasks), desc="  Optimising", unit="mol",
                  ncols=72, dynamic_ncols=True) as pbar:
            for df_idx, mol_h, src in pool.imap_unordered(
                    process_one, tasks, chunksize=4):
                cache[df_idx] = mol_h
                stats[src] = stats.get(src, 0) + 1
                pbar.set_postfix(xtb=stats["xtb"],
                                 eta_h=f"{(time.time()-t0)/max(len(cache),1)
                                          * (len(tasks)-len(cache)) / 3600:.1f}")
                pbar.update(1)


    total   = len(tasks)
    elapsed = time.time() - t0
    print(f"\n{'─'*65}")
    print(f"  Finished in {elapsed/3600:.2f} h  ({elapsed/60:.1f} min)")
    print(f"  xTB optimised   : {stats['xtb']:>5}  ({100*stats['xtb']/total:.1f}%)")
    print(f"  SDF start       : {stats['sdf_start']:>5}  ({100*stats['sdf_start']/total:.1f}%)")
    print(f"  MMFF94s fallback: {stats['mmff94s']:>5}  ({100*stats['mmff94s']/total:.1f}%)")
    print(f"  No conformer    : {stats['no_conformer']:>5}  ({100*stats['no_conformer']/total:.1f}%)")
    print(f"{'─'*65}")

    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "wb") as f:
        pickle.dump(cache, f, protocol=4)
    mb = Path(out_path).stat().st_size / 1e6
    print(f"\n  Saved → {out_path}  ({mb:.1f} MB)")
    print(f"\n  Next steps:")
    print(f"    1. Upload {Path(out_path).name} as a Kaggle dataset")
    print(f"    2. In shiftGat.py change ONE line:")
    print(f'       CACHE_PATH = "/kaggle/input/<dataset>/xtb_conformer_cache.pkl"')


if __name__ == "__main__":
    # Required on Windows — prevents recursive spawning of subprocesses
    multiprocessing.freeze_support()
    print("\n" + "═"*65)
    print("  STEP 1 — Locating xTB binary")
    print("═"*65)

    XTB_BINARY = find_xtb_binary()
    if XTB_BINARY is None or not check_xtb(XTB_BINARY):
        print("""
  xTB not found. Install it with:

      conda install -c conda-forge xtb

  Then re-run this script. If conda is not installed:
      https://docs.conda.io/en/latest/miniconda.html
""")
        sys.exit(1)

    print("\n" + "═"*65)
    print("  STEP 2 — Loading SDF data")
    print("═"*65)

    if not Path(SDF_PATH).exists():
        print(f"\n  ERROR: SDF not found at:\n    {SDF_PATH}")
        print("  Edit the SDF_PATH variable at the top of this script.")
        sys.exit(1)

    df_clean = load_sdf(SDF_PATH)
    print("\n" + "═"*65)
    print("  STEP 3 — Loading MMFF94s warm-start cache")
    print("═"*65)

    fallback_cache = {}
    if FALLBACK_CACHE and Path(FALLBACK_CACHE).exists():
        with open(FALLBACK_CACHE, "rb") as f:
            fallback_cache = pickle.load(f)
        print(f"  Loaded {len(fallback_cache)} entries — skipping re-embedding for these.")
    else:
        print("  No fallback cache — will use SDF coords or fresh MMFF94s embed.")

    print("\n" + "═"*65)
    print("  STEP 4 — Running xTB optimisation")
    print("  Leave this running — expected time: 4–8 hours")
    print("═"*65)

    build_cache(df_clean, fallback_cache, XTB_BINARY, CACHE_OUT)
