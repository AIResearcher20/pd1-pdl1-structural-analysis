import os
import sys
import json
import numpy as np
from pathlib import Path
from scipy.spatial import cKDTree
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(".")
DATA = ROOT / "data"
RESULTS = ROOT / "results" / "5ius_contact_matrix"

CUTOFFS = [4.0, 4.5, 5.0]
CHAINS = ["A", "B", "C", "D"]
COMBOS = [("A", "C"), ("A", "D"), ("B", "C"), ("B", "D")]


def get_col(cif, key):
    val = cif.get(key)
    if val is None:
        return []
    return val if isinstance(val, list) else [val]


def parse_float(v):
    if v in (None, ".", "?", ""):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def load_chain(cif, chain_id):
    groups = get_col(cif, "_atom_site.group_PDB")
    elems = get_col(cif, "_atom_site.type_symbol")
    auth_chains = get_col(cif, "_atom_site.auth_asym_id")
    auth_seqs = get_col(cif, "_atom_site.auth_seq_id")
    xs = get_col(cif, "_atom_site.Cartn_x")
    ys = get_col(cif, "_atom_site.Cartn_y")
    zs = get_col(cif, "_atom_site.Cartn_z")
    alts = get_col(cif, "_atom_site.label_alt_id")
    models = get_col(cif, "_atom_site.pdbx_PDB_model_num")

    atoms = []
    for i in range(len(groups)):
        if groups[i] != "ATOM":
            continue
        if auth_chains[i] != chain_id:
            continue
        if elems[i].upper() in ("H", "D"):
            continue
        alt = alts[i] if i < len(alts) else None
        if alt not in (None, ".", "?", "A"):
            continue
        model = models[i] if i < len(models) else "1"
        if model not in ("1", ".", "?"):
            continue
        x, y, z = parse_float(xs[i]), parse_float(ys[i]), parse_float(zs[i])
        if None in (x, y, z):
            continue
        atoms.append({"xyz": [x, y, z], "res_seq": auth_seqs[i]})
    return atoms


def count_contacts(atoms_a, atoms_b, cutoff):
    if not atoms_a or not atoms_b:
        return 0, 0, set()
    ca = np.array([a["xyz"] for a in atoms_a])
    cb = np.array([b["xyz"] for b in atoms_b])
    tree_a = cKDTree(ca)
    tree_b = cKDTree(cb)
    pairs = tree_a.query_ball_tree(tree_b, cutoff)
    atom_count = 0
    res_pairs = set()
    for i, js in enumerate(pairs):
        for j in js:
            atom_count += 1
            res_pairs.add((atoms_a[i]["res_seq"], atoms_b[j]["res_seq"]))
    return atom_count, len(res_pairs), res_pairs


def main():
    cif_path = DATA / "5ius.cif"
    if not cif_path.exists():
        print("ERROR: 5ius.cif not found")
        sys.exit(1)

    cif = MMCIF2Dict(str(cif_path))
    atoms = {}
    for c in CHAINS:
        atoms[c] = load_chain(cif, c)
        print(f"Chain {c}: {len(atoms[c])} heavy atoms")

    RESULTS.mkdir(parents=True, exist_ok=True)
    report = {}

    for c1, c2 in COMBOS:
        key = f"{c1}-{c2}"
        report[key] = {}
        for cutoff in CUTOFFS:
            n_atom, n_res, _ = count_contacts(atoms[c1], atoms[c2], cutoff)
            report[key][str(cutoff)] = {
                "atom_contact_pairs": n_atom,
                "residue_pair_count": n_res,
            }
            print(f"{key} {cutoff}A: {n_atom} atom pairs, {n_res} residue pairs")

    out = RESULTS / "contact_matrix.json"
    with open(out, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
