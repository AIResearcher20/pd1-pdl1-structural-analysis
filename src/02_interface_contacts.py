import os
import sys
import json
import numpy as np
from pathlib import Path
from scipy.spatial import cKDTree
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(".")
DATA = ROOT / "data"
RESULTS = ROOT / "results"

CUTOFFS = [4.0, 4.5, 5.0]

AA_MAP = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

PAIRS = [
    ("4zqk", "A", "B", "4zqk"),
    ("5ius", "A", "C", "5ius_AC"),
    ("5ius", "B", "D", "5ius_BD"),
]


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


def load_chain_atoms(cif, chain_id):
    groups = get_col(cif, "_atom_site.group_PDB")
    elems = get_col(cif, "_atom_site.type_symbol")
    names = get_col(cif, "_atom_site.label_atom_id")
    resnames = get_col(cif, "_atom_site.label_comp_id")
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
        atoms.append({
            "xyz": [x, y, z],
            "res_name": resnames[i],
            "res_seq": auth_seqs[i],
            "atom_name": names[i],
            "element": elems[i].upper(),
        })
    return atoms


def analyze_pair(atoms_a, atoms_b, cutoff):
    coords_a = np.array([a["xyz"] for a in atoms_a])
    coords_b = np.array([b["xyz"] for b in atoms_b])

    tree_a = cKDTree(coords_a)
    tree_b = cKDTree(coords_b)

    pairs = tree_a.query_ball_tree(tree_b, cutoff)

    atom_contacts = 0
    res_pairs = {}
    res_a = {}
    res_b = {}
    min_dist = {}

    for i, js in enumerate(pairs):
        for j in js:
            atom_contacts += 1
            ra = (atoms_a[i]["res_seq"], atoms_a[i]["res_name"])
            rb = (atoms_b[j]["res_seq"], atoms_b[j]["res_name"])
            key = (ra, rb)
            res_pairs[key] = res_pairs.get(key, 0) + 1
            res_a[ra] = res_a.get(ra, 0) + 1
            res_b[rb] = res_b.get(rb, 0) + 1
            d = float(np.linalg.norm(coords_a[i] - coords_b[j]))
            if key not in min_dist or d < min_dist[key]:
                min_dist[key] = d

    return {
        "cutoff": cutoff,
        "atom_contact_pairs": atom_contacts,
        "residue_pair_count": len(res_pairs),
        "interface_residues_a": sorted(
            [{"res_seq": r[0], "res_name": r[1], "contacts": c} for r, c in res_a.items()],
            key=lambda x: int(x["res_seq"]) if x["res_seq"].lstrip("-").isdigit() else 0
        ),
        "interface_residues_b": sorted(
            [{"res_seq": r[0], "res_name": r[1], "contacts": c} for r, c in res_b.items()],
            key=lambda x: int(x["res_seq"]) if x["res_seq"].lstrip("-").isdigit() else 0
        ),
        "residue_pair_min_distances": [
            {"res_a": k[0][0], "res_a_name": k[0][1],
             "res_b": k[1][0], "res_b_name": k[1][1],
             "min_distance": round(min_dist[k], 3),
             "atom_contacts": res_pairs[k]}
            for k in sorted(res_pairs.keys(),
                            key=lambda x: (x[0][0], x[1][0]))
        ],
    }


def main():
    for pdb_id, chain_a, chain_b, label in PAIRS:
        cif_path = DATA / f"{pdb_id}.cif"
        if not cif_path.exists():
            print(f"ERROR: {cif_path} not found")
            sys.exit(1)

        cif = MMCIF2Dict(str(cif_path))
        atoms_a = load_chain_atoms(cif, chain_a)
        atoms_b = load_chain_atoms(cif, chain_b)

        if not atoms_a or not atoms_b:
            print(f"ERROR: empty chain in {label}")
            sys.exit(1)

        out_dir = RESULTS / label
        out_dir.mkdir(parents=True, exist_ok=True)

        for cutoff in CUTOFFS:
            result = analyze_pair(atoms_a, atoms_b, cutoff)
            result["chain_a"] = chain_a
            result["chain_b"] = chain_b
            result["pdb_id"] = pdb_id
            result["atom_set"] = "heavy_atoms_only"
            result["alt_loc_rule"] = "first_alt_or_blank"
            result["model_rule"] = "model_1_only"

            out_path = out_dir / f"interface_{cutoff}.json"
            with open(out_path, "w") as f:
                json.dump(result, f, indent=2)

            print(f"{label} {cutoff}A: {result['atom_contact_pairs']} atom pairs, "
                  f"{len(result['interface_residues_a'])} residues in {chain_a}, "
                  f"{len(result['interface_residues_b'])} residues in {chain_b}")

    print("Interface contact analysis completed.")


if __name__ == "__main__":
    main()
