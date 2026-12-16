"""Read the exported files with D's published consumer at its recorded revision."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(repo, results, work):
    rev = "571e1ec9b88ab30687817eb2fff0eb4bdf733eb9"
    sources = ["code", "configs", "examples", "results/week1/l4_gates/inputs",
               "results/week2/l4_70s_candidate", "results/week2/l2_preparation/representative_inputs"]
    archive = subprocess.check_output(["git", "-C",str(repo),
                                      "archive", "--format=zip",rev,*sources])
    with zipfile.ZipFile(io.BytesIO(archive)) as files:
        files.extractall(work)
    sys.path.insert(0,str(work/"code"))
    from neutral_atom.layers.l3_rearrangement.bell_handoff import validate_handoff
    from neutral_atom.layers.l5_circuit.week2_batch import recover_trial, single
    published = repo / "results/week2/a_thermal_handoff"
    for name in ('70S_by_draw.csv', '70S_direct.csv', 'summary.json', 'loading/loading_summary.csv', 'loading/index_p04.csv', 'loading/index_p11.csv'):
        if sha(published / name) != sha(results / name):
            raise ValueError(f"Published file differs from replay: {name}")
    data=validate_handoff(json.loads((published/"inputs/bell_handoff.json").read_text(encoding="utf-8")))
    sample_rows=read_rows(results/"70S_by_draw.csv")
    assert len(data["draws"])==len(sample_rows)==512
    for draw,row in zip(data["draws"],sample_rows,strict=True):
        a,b=draw["atoms"]
        assert int(row["draw_id"])==draw["draw_id"] and [row["atom_0"],row["atom_1"]]==[a["atom_id"],b["atom_id"]]
        kept=a["retained"] and b["retained"]
        assert bool(int(row["both_retained"]))==kept
        assert math.isclose(float(row["R_um"]),math.dist(a["xyz_m"],b["xyz_m"])*1e6,abs_tol=1e-12)
        for rank in (1,2):
            v=row[f"V{rank}_over_hbar_rad_s"]
            if kept:
                assert math.isclose(float(v),float(row[f"V{rank}_over_h_MHz"])*2*math.pi*1e6)
            else:
                assert v==row[f"V{rank}_over_h_MHz"]==""
    idxdir=results/"loading"
    template=work/"results/week2/l2_preparation/representative_inputs/baseline_sufficient"
    replay_count=0
    examples=[]
    for label in ("p04","p11"):
        rows=read_rows(idxdir/f"index_{label}.csv")
        for row in rows:
            obj=recover_trial(template,row)
            path=idxdir/row["occupancy_file"]
            assert sha(path)==row["occupancy_sha256"]==obj["provenance"]["verified_sha256"]
            assert int(row["n_atoms"])==sum(int(a["occupied"]) for a in read_rows(path))
            replay_count+=1
        if label=="p11":
            for enough in ("True","False"):
                row=next(r for r in rows if r["resource_sufficient"]==enough)
                run=single((work/"configs/week2/d_a5_70s.json",row,work/f"sample-{enough}",16,32))
                assert run["geometry_success"]==(enough=="True")
                examples.append({k:run[k] for k in ("trial_id","n_atoms","geometry_success","gate_mode")})
    assert replay_count==2000
    return dict(D_revision=rev,D_replay_verified_occupancies=replay_count,
                D_handoff_draws_checked=len(sample_rows),D_integration_examples=examples,
                smoke_settings=dict(thermal_samples=16,shots=32))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--run",type=Path,required=True)
    args=parser.parse_args()
    repo=Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory() as tmp:
        checks=verify(repo,args.run.resolve(),Path(tmp))
    print(json.dumps(checks,ensure_ascii=False,indent=2))
