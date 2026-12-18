"""Run a bounded array scenario in a separate process from the local HTTP server."""
import json
import sys
from pathlib import Path

from neutral_atom.array_lab import experiment, ghz


def scenario(side, width, probability, seed):
    mapping = Path(__file__).resolve().parents[1]/"results/week2/d_handoff/ce_cold/L4/mapping.json"
    result = experiment(side,width,probability,seed,1000)
    result["ghz"] = ghz(width,json.loads(mapping.read_text()),seed)
    return result


if __name__ == "__main__":
    print(json.dumps(scenario(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])),
                     allow_nan=False))
