import os
import sys
import json
from pathlib import Path

ROOT = Path(".")
RESULTS = ROOT / "results"


def load(path):
    if not path.exists():
        print("ERROR: {} not found".format(path))
        sys.exit(1)
    with open(path) as f:
        return json.load(f)


def interface_residue_set(data, chain_key):
    key = "interface_residues_a" if chain_key == "a" else "interface_residues_b"
    return set(r["res_seq"] for r in data[key])


def main():
    out_dir = RESULTS / "comparative"
    out_dir.mkdir(parents=True, exist_ok=True)

    matrix = load(RESULTS / "5ius_contact_matrix" / "contact_matrix.json")

    interfaces = {}
    for label in ("4zqk", "5ius_AC", "5ius_BD"):
        interfaces[label] = {}
        for cutoff in ("4.0", "4.5", "5.0"):
            interfaces[label][cutoff] = load(
                RESULTS / label / ("interface_{}.json".format(cutoff))
            )

    bsa = {}
    for label in ("4zqk", "5ius_AC", "5ius_BD"):
        bsa[label] = load(RESULTS / label / "bsa.json")

    report = {
        "contact_matrix_5ius": matrix,
        "bsa": bsa,
        "interface_summary": {},
        "residue_level_comparison": {},
    }

    for label in interfaces:
        report["interface_summary"][label] = {}
        for cutoff in ("4.0", "4.5", "5.0"):
            d = interfaces[label][cutoff]
            report["interface_summary"][label][cutoff] = {
                "atom_contact_pairs": d["atom_contact_pairs"],
                "residue_pair_count": d["residue_pair_count"],
                "chain_a_residue_count": len(d["interface_residues_a"]),
                "chain_b_residue_count": len(d["interface_residues_b"]),
            }

    for cutoff in ("4.0", "4.5", "5.0"):
        sets = {}
        for label in interfaces:
            d = interfaces[label][cutoff]
            sets[label] = {
                "chain_a": interface_residue_set(d, "a"),
                "chain_b": interface_residue_set(d, "b"),
            }

        ac_common = sets["5ius_AC"]["chain_b"] & sets["5ius_BD"]["chain_b"]
        ac_only = sets["5ius_AC"]["chain_b"] - sets["5ius_BD"]["chain_b"]
        bd_only = sets["5ius_BD"]["chain_b"] - sets["5ius_AC"]["chain_b"]

        report["residue_level_comparison"][cutoff] = {
            "5ius_AC_vs_5ius_BD_chain_b_common": sorted(ac_common),
            "5ius_AC_only_chain_b": sorted(ac_only),
            "5ius_BD_only_chain_b": sorted(bd_only),
            "common_count": len(ac_common),
            "ac_only_count": len(ac_only),
            "bd_only_count": len(bd_only),
        }

    out_path = out_dir / "comparative_report.json"
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)

    print("Wrote {}".format(out_path))

    print("")
    print("BSA summary:")
    for label in bsa:
        b = bsa[label]
        print("  {}: BSA_total={}, per_partner={}".format(
            label, b["bsa_total"], b["bsa_per_partner"]))

    print("")
    print("5IUS contact matrix (4.5 A):")
    for pair in matrix:
        v = matrix[pair]["4.5"]
        print("  {}: {} atom pairs, {} residue pairs".format(
            pair, v["atom_contact_pairs"], v["residue_pair_count"]))


if __name__ == "__main__":
    main()
