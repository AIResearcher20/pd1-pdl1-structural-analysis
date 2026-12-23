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
        "expected_uniprot": {
            "A": "Q9NZQ7",
            "B": "Q15116",
        },
    },
    "5ius": {
        "expected_chains": ["A", "B", "C", "D"],
        "resolution_max": 3.0,
        "expected_uniprot": {
            "A": "Q15116",
            "B": "Q15116",
            "C": "Q9NZQ7",
            "D": "Q9NZQ7",
        },
    },
}

RCSB_URL = "https://files.rcsb.org/download/{}.cif"
SIFTS_URL = "https://www.ebi.ac.uk/pdbe/files/sifts/{}.xml.gz"


AA_MAP = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

ONE_TO_THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP",
    "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY",
    "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER",
    "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}

THREE_TO_ONE = dict(AA_MAP)


def now_utc():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    h = hashlib.sha256()

    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)

    return h.hexdigest()


def normalize_residue(name):
    if name is None:
        return None

    value = str(name).strip().upper()

    if value in THREE_TO_ONE:
        return value

    if value in ONE_TO_THREE:
        return ONE_TO_THREE[value]

    return value


def residue_to_one_letter(name):
    normalized = normalize_residue(name)

    if normalized is None:
        return "X"

    return AA_MAP.get(normalized, "X")


def valid_value(value):
    return value not in (None, "", ".", "?")


def get_col(cif, key):
    value = cif.get(key)

    if value is None:
        return []

    return value if isinstance(value, list) else [value]


def get_first(cif, keys):
    for key in keys:
        for value in get_col(cif, key):
            if valid_value(value):
                return value

    return None


def download(url, dest, min_size=100):
    dest.parent.mkdir(parents=True, exist_ok=True)

    tmp = dest.with_suffix(dest.suffix + ".tmp")

    request = urllib.request.Request(
        url,
        headers={"User-Agent": "PD1-PDL1/1.1"},
    )

    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=45) as response:
                with open(tmp, "wb") as output:
                    while True:
                        chunk = response.read(65536)

                        if not chunk:
                            break

                        output.write(chunk)

            if tmp.stat().st_size < min_size:
                raise RuntimeError("Downloaded file is too small")

            os.replace(tmp, dest)
            return

        except Exception as error:
            if tmp.exists():
                tmp.unlink()

            if attempt == 2:
                raise RuntimeError(
                    "Download failed: {}: {}".format(url, error)
                )


def parse_cif(path):
    return MMCIF2Dict(str(path))


def parse_float(value):
    if not valid_value(value):
        return None

    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def extract_resolution(cif):
    keys = [
        "_refine.ls_d_res_high",
        "_em_3d_reconstruction.resolution",
        "_reflns.d_resolution_high",
    ]

    for key in keys:
        for value in get_col(cif, key):
            resolution = parse_float(value)

            if resolution is not None and resolution > 0:
                return {
                    "value": resolution,
                    "field": key,
                }

    return None


def extract_atoms(cif):
    required = [
        "_atom_site.group_PDB",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
    ]

    missing = [key for key in required if key not in cif]

    if missing:
        raise RuntimeError(
            "Missing atom_site fields: " + ", ".join(missing)
        )

    columns = {
        key: get_col(cif, key)
        for key in required
    }

    n = len(columns["_atom_site.group_PDB"])

    for key, values in columns.items():
        if len(values) != n:
            raise RuntimeError(
                "Column length mismatch: {}".format(key)
            )

    optional = {
        "label_seq_id": get_col(
            cif, "_atom_site.label_seq_id"
        ),
        "ins_code": get_col(
            cif, "_atom_site.pdbx_PDB_ins_code"
        ),
        "alt_id": get_col(
            cif, "_atom_site.label_alt_id"
        ),
        "model": get_col(
            cif, "_atom_site.pdbx_PDB_model_num"
        ),
    }

    atoms = []

    for i in range(n):

        if columns["_atom_site.group_PDB"][i] != "ATOM":
            continue

        element = columns["_atom_site.type_symbol"][i].upper()

        if element in ("H", "D"):
            continue

        x = parse_float(columns["_atom_site.Cartn_x"][i])
        y = parse_float(columns["_atom_site.Cartn_y"][i])
        z = parse_float(columns["_atom_site.Cartn_z"][i])

        if None in (x, y, z):
            continue

        alt = (
            optional["alt_id"][i]
            if i < len(optional["alt_id"])
            else None
        )

        if alt not in (None, ".", "?", "A"):
            continue

        model = (
            optional["model"][i]
            if i < len(optional["model"])
            else "1"
        )

        if model not in ("1", ".", "?"):
            continue

        insertion = (
            optional["ins_code"][i]
            if i < len(optional["ins_code"])
            else None
        )

        if not valid_value(insertion):
            insertion = None

        atoms.append({
            "element": element,
            "atom_name": columns["_atom_site.label_atom_id"][i],
            "res_name": columns["_atom_site.label_comp_id"][i],
            "auth_chain": columns["_atom_site.auth_asym_id"][i],
            "label_chain": columns["_atom_site.label_asym_id"][i],
            "auth_seq": columns["_atom_site.auth_seq_id"][i],
            "label_seq": (
                optional["label_seq_id"][i]
                if i < len(optional["label_seq_id"])
                else None
            ),
            "ins_code": insertion,
            "xyz": [x, y, z],
        })

    if not atoms:
        raise RuntimeError("No valid protein atoms")

    return atoms


def build_chain_map(atoms):
    chains = {}

    for atom in atoms:

        cid = atom["auth_chain"]

        if cid not in chains:
            chains[cid] = {
                "auth_asym_id": cid,
                "label_asym_ids": set(),
                "residues": {},
            }

        chains[cid]["label_asym_ids"].add(
            atom["label_chain"]
        )

        key = (
            atom["auth_seq"],
            atom["ins_code"],
            atom["label_seq"],
        )

        if key not in chains[cid]["residues"]:

            chains[cid]["residues"][key] = {
                "auth_seq": atom["auth_seq"],
                "label_seq": atom["label_seq"],
                "ins_code": atom["ins_code"],
                "res_name": atom["res_name"],
                "one_letter": residue_to_one_letter(
                    atom["res_name"]
                ),
            }

        elif (
            chains[cid]["residues"][key]["res_name"]
            != atom["res_name"]
        ):
            raise RuntimeError(
                "Residue conflict: {} {}".format(cid, key)
            )

    output = {}

    for cid, data in chains.items():

        residues = list(data["residues"].values())

        output[cid] = {
            "auth_asym_id": cid,
            "label_asym_ids": sorted(
                data["label_asym_ids"]
            ),
            "residue_count": len(residues),
            "residues": residues,
        }

    return output


def extract_entity_seqs(cif):
    entity_ids = get_col(
        cif, "_entity_poly_seq.entity_id"
    )
    numbers = get_col(
        cif, "_entity_poly_seq.num"
    )
    monomers = get_col(
        cif, "_entity_poly_seq.mon_id"
    )

    if not entity_ids:
        return {}

    if not (
        len(entity_ids) == len(numbers) == len(monomers)
    ):
        raise RuntimeError(
            "entity_poly_seq column mismatch"
        )

    sequences = {}

    for eid, number, monomer in zip(
        entity_ids, numbers, monomers
    ):

        sequences.setdefault(eid, []).append({
            "position": int(number),
            "monomer": monomer,
            "one_letter": residue_to_one_letter(monomer),
        })

    output = {}

    for eid, items in sequences.items():

        items.sort(key=lambda item: item["position"])

        output[eid] = {
            "length": len(items),
            "sequence": "".join(
                item["one_letter"] for item in items
            ),
            "residues": items,
        }

    return output


def extract_chain_entity(cif):
    asym = get_col(cif, "_struct_asym.id")
    entities = get_col(cif, "_struct_asym.entity_id")

    if len(asym) != len(entities):
        return {}

    return dict(zip(asym, entities))


def extract_assembly(cif):
    assembly_ids = get_col(
        cif, "_pdbx_struct_assembly_gen.assembly_id"
    )
    asym_lists = get_col(
        cif, "_pdbx_struct_assembly_gen.asym_id_list"
    )
    operators = get_col(
        cif, "_pdbx_struct_assembly_gen.oper_expression"
    )

    if not assembly_ids:
        return {
            "status": "not_available",
            "assemblies": {},
        }

    assemblies = {}

    for i, aid in enumerate(assembly_ids):

        if i >= len(asym_lists):
            continue

        chains = [
            chain.strip()
            for chain in asym_lists[i].split(",")
            if chain.strip()
        ]

        assemblies.setdefault(
            aid,
            {
                "chains": set(),
                "operators": set(),
            },
        )

        assemblies[aid]["chains"].update(chains)

        if (
            i < len(operators)
            and valid_value(operators[i])
        ):
            assemblies[aid]["operators"].add(
                operators[i]
            )

    output = {}

    for aid, data in assemblies.items():

        output[aid] = {
            "label_asym_ids": sorted(data["chains"]),
            "oper_expressions": sorted(data["operators"]),
        }

    return {
        "status": "metadata_only",
        "assemblies": output,
        "interpretation": (
            "Assembly metadata extracted; "
            "biological assembly coordinates were not reconstructed."
        ),
    }


def parse_sifts(path):
    mapping = {}

    if path is None:
        return mapping

    with gzip.open(path, "rb") as handle:
        root = ET.parse(handle).getroot()

    for element in root.iter():

        tag = element.tag.rsplit("}", 1)[-1]

        if tag != "residue":
            continue

        pdb_ref = None
        uniprot_ref = None

        for child in element:

            child_tag = child.tag.rsplit("}", 1)[-1]

            if child_tag != "crossRefDb":
                continue

            source = child.attrib.get("dbSource")

            if source == "PDB":
                pdb_ref = child

            elif source == "UniProt":
                uniprot_ref = child

        if pdb_ref is None or uniprot_ref is None:
            continue

        chain = pdb_ref.attrib.get("dbChainId")
        number = pdb_ref.attrib.get("dbResNum")

        if chain is None or number is None:
            continue

        key = (chain, str(number))

        mapping[key] = {
            "pdb_chain": chain,
            "pdb_num": str(number),
            "pdb_res": pdb_ref.attrib.get("dbResName"),
            "uni_acc": uniprot_ref.attrib.get(
                "dbAccessionId"
            ),
            "uni_num": uniprot_ref.attrib.get("dbResNum"),
            "uni_res": uniprot_ref.attrib.get("dbResName"),
        }

    return mapping


def find_sifts_record(chain, auth_seq, insertion, sifts):
    """
    Prefer exact insertion-code matching.

    A bare residue-number fallback is accepted only when
    the corresponding SIFTS record is unique.
    """

    auth_seq = str(auth_seq)
    insertion = str(insertion) if insertion else ""

    exact_key = (chain, auth_seq + insertion)

    if exact_key in sifts:
        return sifts[exact_key], "exact"

    bare_key = (chain, auth_seq)

    if bare_key in sifts:

        related = [
            key for key in sifts
            if key[0] == chain
            and (
                key[1] == auth_seq
                or key[1].startswith(auth_seq)
            )
        ]

        if len(related) == 1:
            return sifts[bare_key], "unique_fallback"

    return None, "no_match"


def validate_mutations(chain_map, sifts, expected_accessions):
    mutations = []
    mappings = []

    for cid, chain in chain_map.items():

        expected_acc = expected_accessions.get(cid)

        for residue in chain["residues"]:

            auth = str(residue["auth_seq"])
            insertion = residue["ins_code"]

            observed = normalize_residue(
                residue["res_name"]
            )

            record, match_method = find_sifts_record(
                cid,
                auth,
                insertion,
                sifts,
            )

            base = {
                "chain": cid,
                "auth_seq": auth,
                "label_seq": residue["label_seq"],
                "ins_code": insertion,
                "observed": observed,
            }

            if record is None:

                mapping = {
                    **base,
                    "status": "not_mapped",
                    "mapping_method": match_method,
                    "reason": "No corresponding SIFTS residue record",
                }

                mappings.append(mapping)

                mutations.append({
                    **base,
                    "reference": None,
                    "uniprot_acc": None,
                    "uniprot_pos": None,
                    "status": "not_mapped",
                    "reason": "No SIFTS mapping available",
                })

                continue

            sifts_pdb = normalize_residue(
                record["pdb_res"]
            )

            reference = normalize_residue(
                record["uni_res"]
            )

            accession = record["uni_acc"]

            accession_ok = (
                expected_acc is None
                or accession == expected_acc
            )

            pdb_residue_ok = (
                observed is not None
                and sifts_pdb is not None
                and observed == sifts_pdb
            )

            accession_status = (
                "matched"
                if accession_ok
                else "mismatch"
            )

            common = {
                **base,
                "sifts_pdb": sifts_pdb,
                "reference": reference,
                "uniprot_acc": accession,
                "uniprot_pos": record["uni_num"],
                "expected_uniprot_acc": expected_acc,
                "accession_status": accession_status,
                "mapping_method": match_method,
            }

            if not accession_ok:

                mapping_status = "unverified"
                mutation_status = "unverified"

                reason = (
                    "SIFTS UniProt accession does not match "
                    "the expected accession for this chain"
                )

            elif not pdb_residue_ok:

                mapping_status = "unverified"
                mutation_status = "unverified"

                reason = (
                    "Observed mmCIF residue does not match "
                    "the SIFTS PDB residue"
                )

            elif reference is None:

                mapping_status = "mapped"
                mutation_status = "reference_unavailable"

                reason = (
                    "PDB-to-UniProt mapping exists, "
                    "but the UniProt reference residue is unavailable"
                )

            elif observed != reference:

                mapping_status = "mapped"
                mutation_status = "verified_difference"

                reason = (
                    "Observed residue matches the SIFTS PDB residue "
                    "and differs from the SIFTS-linked UniProt reference"
                )

            else:

                mapping_status = "mapped"
                mutation_status = "reference_match"

                reason = (
                    "Observed residue matches both the SIFTS PDB "
                    "residue and the SIFTS-linked UniProt reference"
                )

            mappings.append({
                **common,
                "status": mapping_status,
                "mutation_status": mutation_status,
                "reason": reason,
            })

            mutations.append({
                **common,
                "status": mutation_status,
                "reason": reason,
            })

    return mutations, mappings


def summarize_mapping(mutations, sifts_available):
    counts = {
        "reference_match": 0,
        "verified_difference": 0,
        "unverified": 0,
        "not_mapped": 0,
        "reference_unavailable": 0,
    }

    for mutation in mutations:
        status = mutation["status"]

        if status in counts:
            counts[status] += 1

    if not sifts_available:
        overall = "not_available"

    elif counts["unverified"] > 0:
        overall = "partially_unverified"

    elif counts["not_mapped"] > 0:
        overall = "partially_mapped"

    elif counts["reference_unavailable"] > 0:
        overall = "partially_mapped"

    else:
        overall = "mapping_completed"

    return {
        "overall_status": overall,
        "counts": counts,
        "total_residues_evaluated": len(mutations),
        "interpretation": (
            "verified_difference indicates a residue difference "
            "supported by the SIFTS PDB-to-UniProt mapping. "
            "It does not independently establish the experimental "
            "or engineering origin of that difference."
        ),
    }


def validate_entry(pdb_id, spec):

    cif_path = DATA / (pdb_id + ".cif")
    url = RCSB_URL.format(pdb_id.upper())

    if not cif_path.exists():
        download(url, cif_path, min_size=1000)

    cif = parse_cif(cif_path)

    entry_id = get_first(cif, ["_entry.id"])

    if entry_id is None:
        raise RuntimeError(
            "{}: missing _entry.id".format(pdb_id)
        )

    if entry_id.lower() != pdb_id:
        raise RuntimeError(
            "{}: entry ID mismatch: {}".format(
                pdb_id, entry_id
            )
        )

    resolution = extract_resolution(cif)

    if resolution is None:
        raise RuntimeError(
            "{}: resolution unavailable".format(pdb_id)
        )

    if resolution["value"] > spec["resolution_max"]:
        raise RuntimeError(
            "{}: resolution {} exceeds maximum".format(
                pdb_id, resolution["value"]
            )
        )

    atoms = extract_atoms(cif)
    chain_map = build_chain_map(atoms)

    observed_chains = sorted(chain_map.keys())

    missing = [
        chain for chain in spec["expected_chains"]
        if chain not in observed_chains
    ]

    if missing:
        raise RuntimeError(
            "{}: missing chains: {}".format(
                pdb_id, ", ".join(missing)
            )
        )

    for chain in spec["expected_chains"]:

        if chain_map[chain]["residue_count"] == 0:
            raise RuntimeError(
                "{}: chain {} has no residues".format(
                    pdb_id, chain
                )
            )

    entity_sequences = extract_entity_seqs(cif)
    chain_entity = extract_chain_entity(cif)
    assembly = extract_assembly(cif)

    sifts_path = DATA / (pdb_id + "_sifts.xml.gz")
    sifts_url = SIFTS_URL.format(pdb_id)

    sifts_available = False

    try:

        if not sifts_path.exists():
            download(
                sifts_url,
                sifts_path,
                min_size=100,
            )

        with gzip.open(sifts_path, "rb") as handle:
            handle.read(1)

        sifts_available = True

    except Exception:

        if sifts_path.exists():
            sifts_path.unlink()

    sifts_map = parse_sifts(
        sifts_path if sifts_available else None
    )

    mutations, mappings = validate_mutations(
        chain_map,
        sifts_map,
        spec["expected_uniprot"],
    )

    mapping_summary = summarize_mapping(
        mutations,
        sifts_available,
    )

    sequence_records = {}

    for cid, chain in chain_map.items():

        label_ids = chain["label_asym_ids"]

        entity_ids = sorted({
            chain_entity[label]
            for label in label_ids
            if label in chain_entity
        })

        entity_data = {
            entity: entity_sequences[entity]
            for entity in entity_ids
            if entity in entity_sequences
        }

        observed_sequence = "".join(
            residue["one_letter"]
            for residue in chain["residues"]
        )

        sequence_records[cid] = {
            "observed_sequence": observed_sequence,
            "observed_length": len(observed_sequence),
            "entity_ids": entity_ids,
            "construct_sequences": entity_data,
        }

    return {
        "pdb_id": pdb_id,

        "download": {
            "source_url": url,
            "downloaded_at_utc": now_utc(),
            "sha256": sha256(cif_path),
        },

        "structure_validation": {
            "entry_id": entry_id,
            "resolution": resolution["value"],
            "resolution_field": resolution["field"],
            "expected_chains": spec["expected_chains"],
            "observed_chains": observed_chains,
            "protein_atom_count": len(atoms),
            "status": "passed",
        },

        "assembly": assembly,

        "chain_mapping": chain_map,

        "chain_entity_mapping": chain_entity,

        "sequences": sequence_records,

        "entity_poly_sequences": entity_sequences,

        "sifts": {
            "available": sifts_available,
            "source_url": sifts_url,
            "sha256": (
                sha256(sifts_path)
                if sifts_available
                else None
            ),
            "mapping_records": len(sifts_map),
            "mutation_status": mapping_summary["overall_status"],
            "mapping_summary": mapping_summary,
            "expected_uniprot_accessions": spec["expected_uniprot"],
        },

        "mutations": mutations,

        "residue_mappings": mappings,
    }


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)

    with open(path, "w", encoding="utf-8") as handle:
        json.dump(
            data,
            handle,
            indent=2,
            ensure_ascii=False,
        )


def main():

    DATA.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    report = {
        "pipeline": {
            "name": "PD-1/PD-L1 Structural Validation",
            "version": "1.1.0",
            "generated_at_utc": now_utc(),
        },

        "entries": {},

        "documented_notes": {
            "5ius_mutation_discrepancy": {
                "pdb_reported": 11,
                "publication_reported": 10,
                "publication": "Pascolutti et al. 2016",
                "status": "documented_unresolved",
                "note": (
                    "Difference recorded without assuming cause. "
                    "Requires independent verification against "
                    "the original publication and structure records."
                ),
            },

            "5ius_domain_swapping": {
                "status": "literature_reported",
                "note": (
                    "Domain swapping is reported in the literature. "
                    "A+C and B+D are not assumed to represent "
                    "independent physiological complexes."
                ),
                "source": "Pascolutti et al. 2016",
            },

            "4zqk_c93s": {
                "status": "residue_level_validation_required",
                "note": (
                    "C93S should be interpreted using the observed "
                    "mmCIF residue and its SIFTS-linked UniProt mapping."
                ),
            },
        },
    }

    try:

        for pdb_id, spec in PDB_ENTRIES.items():

            print(
                "Validating {}...".format(pdb_id.upper())
            )

            entry = validate_entry(pdb_id, spec)

            report["entries"][pdb_id] = entry

            summary = entry["sifts"]["mapping_summary"]

            print(
                "{}: resolution={} A, chains={}, "
                "SIFTS={}, differences={}".format(
                    pdb_id.upper(),
                    entry["structure_validation"]["resolution"],
                    entry["structure_validation"]["observed_chains"],
                    entry["sifts"]["mutation_status"],
                    summary["counts"]["verified_difference"],
                )
            )

    except Exception as error:

        print("FATAL: {}".format(error))
        sys.exit(1)

    write_json(
        RESULTS / "validation_report.json",
        report,
    )

    write_json(
        RESULTS / "chain_id_mapping.json",
        {
            key: value["chain_mapping"]
            for key, value in report["entries"].items()
        },
    )

    write_json(
        RESULTS / "sequence_mapping.json",
        {
            key: value["sequences"]
            for key, value in report["entries"].items()
        },
    )

    write_json(
        RESULTS / "mutation_validation.json",
        {
            key: {
                "status": value["sifts"]["mutation_status"],
                "summary": value["sifts"]["mapping_summary"],
                "mutations": value["mutations"],
            }
            for key, value in report["entries"].items()
        },
    )

    write_json(
        RESULTS / "provenance.json",
        {
            key: {
                "cif": value["download"],
                "sifts": value["sifts"],
            }
            for key, value in report["entries"].items()
        },
    )

    print("Validation completed.")


if __name__ == "__main__":
    main()
