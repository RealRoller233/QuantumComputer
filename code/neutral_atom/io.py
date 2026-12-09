import csv
import json
import math
from pathlib import Path

from jsonschema import Draft202012Validator

SCHEMA = Path(__file__).with_name("foundation.json")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=invalid_number)


def invalid_number(value):
    raise ValueError(f"invalid JSON number {value}")


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+"\n",
                    encoding="utf-8")


def check(kind, value):
    schema = read(SCHEMA)
    schema["$ref"] = "#/$defs/"+kind
    Draft202012Validator(schema).validate(value)


def load(config):
    refs = read(config)
    check("bundle", refs)
    data = {}
    for name, ref in refs.items():
        data[name] = read(config.parent / ref)
        check(name, data[name])
    return data


def index_atoms(record):
    atoms = record["atoms"]
    lookup = {a["atom_id"]: a for a in atoms}
    if len(lookup) != len(atoms):
        raise ValueError("duplicate atom_id")
    return lookup


def check_geometry(data):
    initial = index_atoms(data["preparation"])
    arrival = data["arrival"]
    final = index_atoms(arrival)
    if final.keys() - initial.keys():
        raise ValueError("arrival references an unprepared atom")
    if not arrival["success"]:
        if not arrival["reason"]:
            raise ValueError("missing rearrangement failure reason")
        return
    gate = data["gate"]
    ids = gate["atom_ids"]
    if len(set(ids)) != 2 or set(ids)-final.keys() or arrival["reason"] is not None:
        raise ValueError("invalid gate operands or arrival status")
    distance = math.dist(*(final[i]["xyz_m"] for i in ids))
    if not math.isclose(distance, gate["distance_m"], rel_tol=1e-8):
        raise ValueError("gate distance disagrees with arrival coordinates")
    if gate["duration_s"] != data["machine"]["gate_time_s"]:
        raise ValueError("gate event or pulse duration mismatch")


def table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
