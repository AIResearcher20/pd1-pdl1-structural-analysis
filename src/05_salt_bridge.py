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

PAIRS = [
    ("4zqk", "A", "B", "4zqk"),
    ("5ius", "A", "C", "5ius_AC"),
    ("5ius", "B", "D", "5ius_BD"),
]

ACIDIC = {"ASP": ["OD1", "OD2"], "GLU": ["OE1", "OE2"]}
BASIC_ARG_LYS = {"ARG": ["NH1", "NH2", "NE"], "LYS": ["NZ"]}
BASIC_HIS = {"HIS": ["ND1", "NE2"]}

SALT_CUTOFF = 4.0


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


def load_sidechain_atoms(cif, chain_id):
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
        x = parse_float(xs[i])
        y = parse_float(ys[i])
        z = parse_float(zs[i])
        if None in (x, y, z):
            continue
        atoms.append({
            "xyz": [x, y, z],
            "res_name": resnames[i],
            "res_seq": auth_seqs[i],
            "atom_name": names[i],
        })
    return atoms


def find_salt_bridges(atoms_a, atoms_b, chain_a, chain_b):
    acidic_a = [a for a in atoms_a if a["res_name"] in ACIDIC
                and a["atom_name"] in ACIDIC[a["res_name"]]]
    basic_a = [a for a in atoms_a if a["res_name"] in BASIC_ARG_LYS
               and a["atom_name"] in BASIC_ARG_LYS[a["res_name"]]]
    his_a = [a for a in atoms_a if a["res_name"] in BASIC_HIS
             and a["atom_name"] in BASIC_HIS[a["res_name"]]]

    acidic_b = [b for b in atoms_b if b["res_name"] in ACIDIC
                and b["atom_name"] in ACIDIC[b["res_name"]]]
    basic_b = [b for b in atoms_b if b["res_name"] in BASIC_ARG_LYS
               and b["atom_name"] in BASIC_ARG_LYS[b["res_name"]]]
    his_b = [b for b in atoms_b if b["res_name"] in BASIC_HIS
             and b["atom_name"] in BASIC_HIS[b["res_name"]]]

    results = {"arg_lys_asp_glu": [], "his_asp_glu": []}

    def match(acid_list, base_list, category, acid_chain, base_chain):
        if not acid_list or not base_list:
            return
        ca = np.array([x["xyz"] for x in acid_list])
        cb = np.array([x["xyz"] for x in base_list])
        tree_a = cKDTree(ca)
        tree_b = cKDTree(cb)
        pairs = tree_a.query_ball_tree(tree_b, SALT_CUTOFF)
        for i, js in enumerate(pairs):
            for j in js:
                d = float(np.linalg.norm(ca[i] - cb[j]))
                results[category].append({
                    "acid_chain": acid_chain,
                    "acid_res": acid_list[i]["res_seq"],
                    "acid_res_name": acid_list[i]["res_name"],
                    "acid_atom": acid_list[i]["atom_name"],
                    "base_chain": base_chain,
                    "base_res": base_list[j]["res_seq"],
                    "base_res_name": base_list[j]["res_name"],
                    "base_atom": base_list[j]["atom_name"],
                    "distance": round(d, 3),
                })

    match(acidic_a, basic_b, "arg_lys_asp_glu", chain_a, chain_b)
    match(acidic_b, basic_a, "arg_lys_asp_glu", chain_b, chain_a)
    match(acidic_a, his_b, "his_asp_glu", chain_a, chain_b)
    match(acidic_b, his_a, "his_asp_glu", chain_b, chain_a)

    return results


def main():
    for pdb_id, chain_a, chain_b, label in PAIRS:
        cif_path = DATA / (pdb_id + ".cif")
        if not cif_path.exists():
            print("ERROR: {} not found".format(cif_path))
            sys.exit(1)

        cif = MMCIF2Dict(str(cif_path))
        atoms_a = load_sidechain_atoms(cif, chain_a)
        atoms_b = load_sidechain_atoms(cif, chain_b)

        bridges = find_salt_bridges(atoms_a, atoms_b, chain_a, chain_b)

        out_dir = RESULTS / label
        out_dir.mkdir(parents=True, exist_ok=True)

        result = {
            "pdb_id": pdb_id,
            "chain_a": chain_a,
            "chain_b": chain_b,
            "cutoff_angstrom": SALT_CUTOFF,
            "definition": "side-chain oxygen of Asp/Glu within cutoff of side-chain nitrogen of Arg/Lys or His",
            "arg_lys_asp_glu_count": len(bridges["arg_lys_asp_glu"]),
            "his_asp_glu_count": len(bridges["his_asp_glu"]),
            "arg_lys_asp_glu": bridges["arg_lys_asp_glu"],
            "his_asp_glu": bridges["his_asp_glu"],
            "interpretation_limit": "His-Asp/Glu contacts are protonation-dependent and not reported as confirmed salt bridges",
        }

        out_path = out_dir / "salt_bridges.json"
        with open(out_path, "w") as f:
            json.dump(result, f, indent=2)

        print("{}: Arg/Lys-Asp/Glu={}, His-Asp/Glu={}".format(
            label, len(bridges["arg_lys_asp_glu"]), len(bridges["his_asp_glu"])))


if __name__ == "__main__":
    main()
