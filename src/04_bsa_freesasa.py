import os
import sys
import json
import freesasa
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(".")
DATA = ROOT / "data"
RESULTS = ROOT / "results"

PAIRS = [
    ("4zqk", "A", "B", "4zqk"),
    ("5ius", "A", "C", "5ius_AC"),
    ("5ius", "B", "D", "5ius_BD"),
]

PROTEIN_RES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "MSE",
}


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


def write_chain_pdb(cif, chain_id, out_path):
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

    lines = []
    for i in range(len(groups)):
        if groups[i] != "ATOM":
            continue
        if auth_chains[i] != chain_id:
            continue
        if resnames[i] not in PROTEIN_RES:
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
        atom_name = names[i]
        if len(atom_name) < 4:
            atom_name = " " + atom_name.ljust(3)
        res_name = resnames[i].rjust(3)
        seq = str(auth_seqs[i]).rjust(4)
        line = (
            f"ATOM  {i+1:5d} {atom_name} {res_name} {chain_id}{seq}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elems[i]:>2s}\n"
        )
        lines.append(line)
    lines.append("END\n")
    with open(out_path, "w") as f:
        f.writelines(lines)


def calc_sasa(pdb_path, params):
    structure = freesasa.Structure(str(pdb_path))
    result = freesasa.calc(structure, params)
    return result.totalArea()


def main():
    params = freesasa.Parameters({
        "algorithm": freesasa.LeeRichards,
        "n-slices": 100,
        "probe-radius": 1.4,
    })

    for pdb_id, chain_a, chain_b, label in PAIRS:
        cif_path = DATA / f"{pdb_id}.cif"
        if not cif_path.exists():
            print(f"ERROR: {cif_path} not found")
            sys.exit(1)

        cif = MMCIF2Dict(str(cif_path))
        out_dir = RESULTS / label
        out_dir.mkdir(parents=True, exist_ok=True)

        pdb_a = out_dir / f"chain_{chain_a}.pdb"
        pdb_b = out_dir / f"chain_{chain_b}.pdb"
        pdb_complex = out_dir / f"complex_{chain_a}{chain_b}.pdb"

        write_chain_pdb(cif, chain_a, pdb_a)
        write_chain_pdb(cif, chain_b, pdb_b)

        with open(pdb_complex, "w") as out:
            for p in (pdb_a, pdb_b):
                with open(p) as inp:
                    for line in inp:
                        if line.startswith("ATOM"):
                            out.write(line)
            out.write("END\n")

        sasa_a = calc_sasa(pdb_a, params)
        sasa_b = calc_sasa(pdb_b, params)
        sasa_complex = calc_sasa(pdb_complex, params)

        bsa_a = sasa_a - sasa_complex
        bsa_b = sasa_b - sasa_complex
        bsa_total = bsa_a + bsa_b

        result = {
            "pdb_id": pdb_id,
            "chain_a": chain_a,
            "chain_b": chain_b,
            "sasa_chain_a": round(sasa_a, 2),
            "sasa_chain_b": round(sasa_b, 2),
            "sasa_complex": round(sasa_complex, 2),
            "bsa_chain_a": round(bsa_a, 2),
            "bsa_chain_b": round(bsa_b, 2),
            "bsa_total": round(bsa_total, 2),
            "probe_radius": 1.4,
            "algorithm": "LeeRichards",
            "n_slices": 100,
            "protein_residues_only": True,
            "alt_loc_rule": "first_alt_or_blank",
            "model_rule": "model_1_only",
        }

        if bsa_a < 0 or bsa_b < 0 or bsa_total < 0:
            print(f"WARNING: negative BSA in {label}: {result}")

        out_path = out_dir / "bsa.json"
        with open(out_path, "w") as f:
            json.dump(result, f, indent=2)

        print(f"{label}: BSA_A={bsa_a:.1f}, BSA_B={bsa_b:.1f}, total={bsa_total:.1f} A^2")


if __name__ == "__main__":
    main()
