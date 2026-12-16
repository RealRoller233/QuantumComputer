"""D's file interface to B. Keep static geometry and motion samples distinct."""
import argparse
import hashlib
from pathlib import Path

from ...io import read, write
from .b_adapter import adapt_geometry
from .bell_handoff import build_handoff
from .json_interface import read_output_json
from .transport import VERSION as TRANSPORT


def export(source):
    source = Path(source)
    if read(source)["schema_version"] == TRANSPORT:
        # Thermal records have ordered draws, not the site metadata of static geometry.
        return build_handoff(source)
    record = read_output_json(source)
    provenance = record["source_input"]
    if "json_input" in provenance:
        return adapt_geometry(record)
    if "occupancy" not in provenance or "a_trial_digest" not in provenance:
        raise ValueError("missing A batch or D single-layout provenance")
    # B expects the hash of a JSON input. A publishes a JSON result with a distinct
    # hash for the upstream CSV. Preserve both without mislabelling that CSV as JSON.
    provenance["json_input"] = dict(path=source.name, sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    result = adapt_geometry(record)
    result["source"].update(input_kind="A_batch_geometry_json", occupancy=provenance["occupancy"],
                            a_trial_digest=provenance["a_trial_digest"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("choose a fresh output path")
    write(args.out, export(args.source))
