import os
import sys
import json
import gzip
import hashlib
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(".")
DATA = ROOT / "data"
RESULTS = ROOT / "results" / "validation"

PDB_ENTRIES = {
    "4zqk": {
        "expected_chains": ["A", "B"],
        "resolution_max": 3.0,
    },
    "5ius": {
        "expected_chains": ["A", "B", "C", "D"],
        "resolution_max": 3.0,
    },
}

RCSB_URL = "https://files.rcsb.org/download/{}.cif"
SIFTS_URL = "https://www.ebi.ac.uk/pdbe/files/sifts/{}.xml.gz"

AA_MAP = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}


def now_utc():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def get_col(cif, key):
    val = cif.get(key)
    if val is None:
        return []
    return val if isinstance(val, list) else [val]


def get_first(cif, keys):
    for k in keys:
        for v in get_col(cif, k):
            if v not in (".", "?", "", None):
                return v
    return None


def download(url, dest, min_size=100):
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    req = urllib.request.Request(url, headers={"User-Agent": "PD1-PDL1/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                with open(tmp, "wb") as out:
                    while True:
                        chunk = resp.read(65536)
                        if not chunk:
                            break
                        out.write(chunk)
            if tmp.stat().st_size < min_size:
                raise RuntimeError("file too small")
            os.replace(tmp, dest)
            return
        except Exception as e:
            if tmp.exists():
                tmp.unlink()
            if attempt == 2:
                raise RuntimeError(f"download failed: {url}: {e}")


def parse_cif(path):
    return MMCIF2Dict(str(path))


def parse_float(v):
    if v in (None, ".", "?", ""):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def extract_resolution(cif):
    for key in ["_refine.ls_d_res_high", "_em_3d_reconstruction.resolution",
                "_reflns.d_resolution_high"]:
        for v in get_col(cif, key):
            r = parse_float(v)
            if r is not None and r > 0:
                return {"value": r, "field": key}
    return None


def extract_atoms(cif):
    required = [
        "_atom_site.group_PDB", "_atom_site.type_symbol",
        "_atom_site.label_atom_id", "_atom_site.label_comp_id",
        "_atom_site.label_asym_id", "_atom_site.auth_asym_id",
        "_atom_site.auth_seq_id", "_atom_site.Cartn_x",
        "_atom_site.Cartn_y", "_atom_site.Cartn_z",
    ]
    missing = [k for k in required if k not in cif]
    if missing:
        raise RuntimeError("missing atom_site fields: " + ", ".join(missing))

    cols = {k: get_col(cif, k) for k in required}
    n = len(cols["_atom_site.group_PDB"])
    for k, v in cols.items():
        if len(v) != n:
            raise RuntimeError(f"column length mismatch: {k}")

    opt = {
        "label_seq_id": get_col(cif, "_atom_site.label_seq_id"),
        "ins_code": get_col(cif, "_atom_site.pdbx_PDB_ins_code"),
        "alt_id": get_col(cif, "_atom_site.label_alt_id"),
        "model": get_col(cif, "_atom_site.pdbx_PDB_model_num"),
    }

    atoms = []
    for i in range(n):
        if cols["_atom_site.group_PDB"][i] != "ATOM":
            continue
        elem = cols["_atom_site.type_symbol"][i].upper()
        if elem in ("H", "D"):
            continue
        x = parse_float(cols["_atom_site.Cartn_x"][i])
        y = parse_float(cols["_atom_site.Cartn_y"][i])
        z = parse_float(cols["_atom_site.Cartn_z"][i])
        if None in (x, y, z):
            continue

        alt = opt["alt_id"][i] if i < len(opt["alt_id"]) else None
        if alt not in (None, ".", "?", "A"):
            continue

        model = opt["model"][i] if i < len(opt["model"]) else "1"
        if model not in ("1", ".", "?"):
            continue

        ins = opt["ins_code"][i] if i < len(opt["ins_code"]) else None
        if ins in (".", "?", ""):
            ins = None

        atoms.append({
            "element": elem,
            "atom_name": cols["_atom_site.label_atom_id"][i],
            "res_name": cols["_atom_site.label_comp_id"][i],
            "auth_chain": cols["_atom_site.auth_asym_id"][i],
            "label_chain": cols["_atom_site.label_asym_id"][i],
            "auth_seq": cols["_atom_site.auth_seq_id"][i],
            "label_seq": opt["label_seq_id"][i] if i < len(opt["label_seq_id"]) else None,
            "ins_code": ins,
            "xyz": [x, y, z],
        })

    if not atoms:
        raise RuntimeError("no valid protein atoms")
    return atoms


def build_chain_map(atoms):
    chains = {}
    for a in atoms:
        cid = a["auth_chain"]
        if cid not in chains:
            chains[cid] = {
                "auth_asym_id": cid,
                "label_asym_ids": set(),
                "residues": {},
            }
        chains[cid]["label_asym_ids"].add(a["label_chain"])
        key = (a["auth_seq"], a["ins_code"], a["label_seq"])
        if key not in chains[cid]["residues"]:
            chains[cid]["residues"][key] = {
                "auth_seq": a["auth_seq"],
                "label_seq": a["label_seq"],
                "ins_code": a["ins_code"],
                "res_name": a["res_name"],
                "one_letter": AA_MAP.get(a["res_name"], "X"),
            }
        elif chains[cid]["residues"][key]["res_name"] != a["res_name"]:
            raise RuntimeError(f"residue conflict: {cid} {key}")

    out = {}
    for cid, d in chains.items():
        residues = list(d["residues"].values())
        out[cid] = {
            "auth_asym_id": cid,
            "label_asym_ids": sorted(d["label_asym_ids"]),
            "residue_count": len(residues),
            "residues": residues,
        }
    return out


def extract_entity_seqs(cif):
    eids = get_col(cif, "_entity_poly_seq.entity_id")
    nums = get_col(cif, "_entity_poly_seq.num")
    mons = get_col(cif, "_entity_poly_seq.mon_id")
    if not eids:
        return {}
    if not (len(eids) == len(nums) == len(mons)):
        raise RuntimeError("entity_poly_seq column mismatch")
    seqs = {}
    for eid, num, mon in zip(eids, nums, mons):
        seqs.setdefault(eid, []).append({
            "position": int(num),
            "monomer": mon,
            "one_letter": AA_MAP.get(mon, "X"),
        })
    out = {}
    for eid, items in seqs.items():
        items.sort(key=lambda x: x["position"])
        out[eid] = {
            "length": len(items),
            "sequence": "".join(x["one_letter"] for x in items),
            "residues": items,
        }
    return out


def extract_chain_entity(cif):
    asym = get_col(cif, "_struct_asym.id")
    ent = get_col(cif, "_struct_asym.entity_id")
    if len(asym) != len(ent):
        return {}
    return dict(zip(asym, ent))


def extract_assembly(cif):
    aids = get_col(cif, "_pdbx_struct_assembly_gen.assembly_id")
    alists = get_col(cif, "_pdbx_struct_assembly_gen.asym_id_list")
    opers = get_col(cif, "_pdbx_struct_assembly_gen.oper_expression")
    if not aids:
        return {"status": "not_available", "assemblies": {}}
    asm = {}
    for i, aid in enumerate(aids):
        chains = [c.strip() for c in alists[i].split(",") if c.strip()]
        asm.setdefault(aid, {"chains": set(), "opers": set()})
        asm[aid]["chains"].update(chains)
        if i < len(opers) and opers[i] not in (".", "?"):
            asm[aid]["opers"].add(opers[i])
    out = {}
    for aid, d in asm.items():
        out[aid] = {
            "label_asym_ids": sorted(d["chains"]),
            "oper_expressions": sorted(d["opers"]),
        }
    return {"status": "metadata_only", "assemblies": out}


def parse_sifts(path):
    mapping = {}
    if path is None:
        return mapping
    with gzip.open(path, "rb") as f:
        root = ET.parse(f).getroot()
    for elem in root.iter():
        tag = elem.tag.rsplit("}", 1)[-1]
        if tag != "residue":
            continue
        pdb_ref = None
        uni_ref = None
        for child in elem:
            if child.tag.rsplit("}", 1)[-1] != "crossRefDb":
                continue
            src = child.attrib.get("dbSource")
            if src == "PDB":
                pdb_ref = child
            elif src == "UniProt":
                uni_ref = child
        if pdb_ref is None or uni_ref is None:
            continue
        chain = pdb_ref.attrib.get("dbChainId")
        num = pdb_ref.attrib.get("dbResNum")
        if chain is None or num is None:
            continue
        mapping[(chain, num)] = {
            "pdb_chain": chain,
            "pdb_num": num,
            "pdb_res": pdb_ref.attrib.get("dbResName"),
            "uni_acc": uni_ref.attrib.get("dbAccessionId"),
            "uni_num": uni_ref.attrib.get("dbResNum"),
            "uni_res": uni_ref.attrib.get("dbResName"),
        }
    return mapping


def validate_mutations(chain_map, sifts):
    mutations = []
    mappings = []
    for cid, chain in chain_map.items():
        for res in chain["residues"]:
            auth = str(res["auth_seq"])
            ins = res["ins_code"]
            obs = res["res_name"].strip().upper() if res["res_name"] else None
            key_auth = (cid, auth)
            key_ins = (cid, auth + (ins or ""))
            s = sifts.get(key_ins) or sifts.get(key_auth)

            if s is None:
                mappings.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "status": "not_mapped",
                })
                mutations.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "reference": None,
                    "uniprot_acc": None, "uniprot_pos": None, "status": "not_mapped",
                })
                continue

            s_pdb = s["pdb_res"].strip().upper() if s["pdb_res"] else None
            ref = s["uni_res"].strip().upper() if s["uni_res"] else None

            if obs is None or s_pdb is None or obs != s_pdb:
                mappings.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "sifts_pdb": s_pdb,
                    "reference": ref, "uniprot_acc": s["uni_acc"],
                    "uniprot_pos": s["uni_num"], "status": "unverified",
                })
                mutations.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "sifts_pdb": s_pdb,
                    "reference": ref, "uniprot_acc": s["uni_acc"],
                    "uniprot_pos": s["uni_num"], "status": "unverified",
                    "reason": "observed mmCIF residue does not match SIFTS PDB residue",
                })
            elif ref is not None and obs != ref:
                mappings.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "sifts_pdb": s_pdb,
                    "reference": ref, "uniprot_acc": s["uni_acc"],
                    "uniprot_pos": s["uni_num"], "status": "mapped",
                })
                mutations.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "reference": ref,
                    "uniprot_acc": s["uni_acc"], "uniprot_pos": s["uni_num"],
                    "status": "verified",
                    "reason": "observed residue matches SIFTS PDB residue and differs from UniProt reference",
                })
            else:
                mappings.append({
                    "chain": cid, "auth_seq": auth, "label_seq": res["label_seq"],
                    "ins_code": ins, "observed": obs, "sifts_pdb": s_pdb,
                    "reference": ref, "uniprot_acc": s["uni_acc"],
                    "uniprot_pos": s["uni_num"], "status": "mapped",
                })
    return mutations, mappings


def validate_entry(pdb_id, spec):
    cif_path = DATA / f"{pdb_id}.cif"
    url = RCSB_URL.format(pdb_id.upper())
    if not cif_path.exists():
        download(url, cif_path, min_size=1000)

    cif = parse_cif(cif_path)
    eid = get_first(cif, ["_entry.id"])
    if eid is None:
        raise RuntimeError(f"{pdb_id}: missing _entry.id")
    if eid.lower() != pdb_id:
        raise RuntimeError(f"{pdb_id}: entry id mismatch: {eid}")

    res = extract_resolution(cif)
    if res is None:
        raise RuntimeError(f"{pdb_id}: resolution unavailable")
    if res["value"] > spec["resolution_max"]:
        raise RuntimeError(f"{pdb_id}: resolution {res['value']} exceeds maximum")

    atoms = extract_atoms(cif)
    chain_map = build_chain_map(atoms)
    observed = sorted(chain_map.keys())
    missing = [c for c in spec["expected_chains"] if c not in observed]
    if missing:
        raise RuntimeError(f"{pdb_id}: missing chains: {', '.join(missing)}")
    for c in spec["expected_chains"]:
        if chain_map[c]["residue_count"] == 0:
            raise RuntimeError(f"{pdb_id}: chain {c} has no residues")

    entity_seqs = extract_entity_seqs(cif)
    chain_entity = extract_chain_entity(cif)
    assembly = extract_assembly(cif)

    sifts_path = DATA / f"{pdb_id}_sifts.xml.gz"
    sifts_url = SIFTS_URL.format(pdb_id)
    sifts_ok = False
    try:
        if not sifts_path.exists():
            download(sifts_url, sifts_path, min_size=100)
        with gzip.open(sifts_path, "rb") as f:
            f.read(1)
        sifts_ok = True
    except Exception:
        if sifts_path.exists():
            sifts_path.unlink()

    sifts_map = parse_sifts(sifts_path if sifts_ok else None)
    mutations, mappings = validate_mutations(chain_map, sifts_map)

    if not sifts_ok:
        mut_status = "not_mapped"
    elif any(m["status"] == "unverified" for m in mutations):
        mut_status = "partially_unverified"
    elif any(m["status"] == "not_mapped" for m in mutations):
        mut_status = "partially_mapped"
    else:
        mut_status = "mapping_completed"

    seq_records = {}
    for cid, chain in chain_map.items():
        label_ids = chain["label_asym_ids"]
        ent_ids = sorted({chain_entity[l] for l in label_ids if l in chain_entity})
        ent_data = {e: entity_seqs[e] for e in ent_ids if e in entity_seqs}
        obs_seq = "".join(r["one_letter"] for r in chain["residues"])
        seq_records[cid] = {
            "observed_sequence": obs_seq,
            "observed_length": len(obs_seq),
            "entity_ids": ent_ids,
            "construct_sequences": ent_data,
        }

    return {
        "pdb_id": pdb_id,
        "download": {
            "source_url": url,
            "downloaded_at_utc": now_utc(),
            "sha256": sha256(cif_path),
        },
        "structure_validation": {
            "entry_id": eid,
            "resolution": res["value"],
            "resolution_field": res["field"],
            "expected_chains": spec["expected_chains"],
            "observed_chains": observed,
            "protein_atom_count": len(atoms),
            "status": "passed",
        },
        "assembly": assembly,
        "chain_mapping": chain_map,
        "chain_entity_mapping": chain_entity,
        "sequences": seq_records,
        "entity_poly_sequences": entity_seqs,
        "sifts": {
            "available": sifts_ok,
            "source_url": sifts_url,
            "sha256": sha256(sifts_path) if sifts_ok else None,
            "mapping_records": len(sifts_map),
            "mutation_status": mut_status,
        },
        "mutations": mutations,
        "residue_mappings": mappings,
    }


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    report = {
        "pipeline": {
            "name": "PD-1/PD-L1 Structural Validation",
            "version": "1.0.0",
            "generated_at_utc": now_utc(),
        },
        "entries": {},
        "documented_notes": {
            "5ius_mutation_discrepancy": {
                "pdb_reported": 11,
                "publication_reported": 10,
                "publication": "Pascolutti et al. 2016",
                "status": "documented_unresolved",
                "note": "Difference recorded without assuming cause",
            },
            "5ius_domain_swapping": {
                "status": "literature_reported",
                "note": "Domain swapping treated as crystallization artifact; A+C and B+D not assumed independent physiological complexes",
                "source": "Pascolutti et al. 2016",
            },
            "4zqk_c93s": {
                "status": "requires_residue_level_validation",
                "note": "C93S must be verified against observed mmCIF residue and UniProt mapping",
            },
        },
    }

    try:
        for pdb_id, spec in PDB_ENTRIES.items():
            print(f"Validating {pdb_id.upper()}...")
            entry = validate_entry(pdb_id, spec)
            report["entries"][pdb_id] = entry
            print(f"{pdb_id.upper()}: resolution={entry['structure_validation']['resolution']} A, "
                  f"chains={entry['structure_validation']['observed_chains']}, "
                  f"SIFTS={entry['sifts']['mutation_status']}")
    except Exception as e:
        print(f"FATAL: {e}")
        sys.exit(1)

    write_json(RESULTS / "validation_report.json", report)
    write_json(RESULTS / "chain_id_mapping.json",
               {k: v["chain_mapping"] for k, v in report["entries"].items()})
    write_json(RESULTS / "sequence_mapping.json",
               {k: v["sequences"] for k, v in report["entries"].items()})
    write_json(RESULTS / "mutation_validation.json",
               {k: {"status": v["sifts"]["mutation_status"], "mutations": v["mutations"]}
                for k, v in report["entries"].items()})
    write_json(RESULTS / "provenance.json",
               {k: {"cif": v["download"], "sifts": v["sifts"]}
                for k, v in report["entries"].items()})

    print("Validation completed.")


if __name__ == "__main__":
    main()
