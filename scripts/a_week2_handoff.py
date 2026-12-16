"""Build the A handoff from saved spectra, D draws and the accepted A simulation."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "results/week2/a_thermal_handoff/inputs"


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dump(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+"\n",
                    encoding="utf-8", newline="\n")


def spectrum(directory, prefix, n_eig):
    r, energies, weights = (np.loadtxt(directory / f"{prefix}_{field}.csv", delimiter=",")
                            for field in ("r", "energyLevels", "highlight"))
    if energies.shape != weights.shape or energies.shape != (len(r), n_eig):
        raise ValueError("energy/weight axes differ")
    rows = {}
    for radius, levels, overlaps in zip(r, energies, weights, strict=True):
        if not (np.isfinite(levels).all() and np.isfinite(overlaps).all() and
                np.min(overlaps) >= 0 and np.max(overlaps) <= 1):
            raise ValueError("invalid eigensystem")
        row = dict(R_um=float(radius), theta_deg=90, raw_spectrum=prefix)
        for rank, j in enumerate(np.argsort(-overlaps, kind="stable")[:2], 1):
            row[f"eigen_col_{rank}_zero_based"] = int(j)
            row[f"weight_{rank}"] = float(overlaps[j])
            row[f"V{rank}_over_h_MHz"] = float(levels[j])*1000
            row[f"V{rank}_over_hbar_rad_s"] = 2*math.pi*1e9*float(levels[j])
        rows[radius] = row
    return rows


def interactions(out, repo):
    gate = load(repo / "results/week2/l4_70s_candidate/rydberg_gate.json")
    handoff = load(INPUT / "bell_handoff.json")
    machine = load(repo / "configs/machine/l2_preparation.json")
    assert machine["atom"]["bias_field_direction"] == "z"
    assert handoff["coordinate_frame"]=="lab_xyz" and handoff["coordinate_unit"]=="m"
    assert handoff["axial_motion"]=="fixed_input_plane_and_zero_axial_velocity"
    coarse = spectrum(repo / "results/week1/l2_preparation", "arc_theta90", 200)
    refined = spectrum(INPUT, "arc_convergence_baseline_n400", 400)
    radii_common = sorted(set(coarse) & set(refined))
    cross = max(abs(coarse[r]["V1_over_h_MHz"]/refined[r]["V1_over_h_MHz"]-1) for r in radii_common)
    assert cross < 1e-7
    # Focus the exported interpolation on the interval bracketing this D sample.
    grid = {r:row for r,row in coarse.items() if 2.5 <= r <= 5}
    grid[3.6] = refined[3.6]
    assert math.isclose(gate["distance_m"]*1e6,3.6)
    assert math.isclose(grid[3.6]["V1_over_hbar_rad_s"],gate["interaction_rad_s"],rel_tol=1e-10)
    r = np.array(sorted(grid))
    table(out / "70S_direct.csv", [grid[x] for x in r])
    models = []
    loo = []
    for rank in (1,2):
        values=np.array([grid[x][f"V{rank}_over_h_MHz"] for x in r])
        assert np.all(values>0)
        models.append(PchipInterpolator(np.log(r),np.log(values),extrapolate=False))
        errors = []
        for i in range(1,len(r)-1):
            keep = np.arange(len(r)) != i
            model = PchipInterpolator(np.log(r[keep]),np.log(values[keep]),extrapolate=False)
            errors.append(abs(float(np.exp(model(np.log(r[i]))))/values[i]-1))
        loo.append(max(errors))
    draws, kept_r, angle_z = [], [], []
    bound_count = 0
    for i, draw in enumerate(handoff["draws"]):
        a,b=draw["atoms"]
        assert draw["draw_id"]==i and [a["atom_id"],b["atom_id"]]==handoff["atom_ids"]
        delta=(np.array(b["xyz_m"])-a["xyz_m"])*1e6
        dist=float(np.linalg.norm(delta))
        bound=a["initially_bound"] and b["initially_bound"]
        retained=a["retained"] and b["retained"]
        assert not retained or bound
        bound_count+=int(bound)
        row=dict(draw_id=i,atom_0=a["atom_id"],atom_1=b["atom_id"],both_initially_bound=int(bound),
                 both_retained=int(retained),R_um=dist,theta_deg="",phi_lab_deg="",
                 V1_over_h_MHz="",V1_over_hbar_rad_s="",V2_over_h_MHz="",V2_over_hbar_rad_s="")
        if retained:
            theta=math.degrees(math.acos(delta[2]/dist))
            assert math.isclose(theta,90,abs_tol=1e-8) and r[0]<=dist<=r[-1]
            row.update(theta_deg=theta,phi_lab_deg=math.degrees(math.atan2(delta[1],delta[0])))
            angle_z.append(theta)
            kept_r.append(dist)
            for rank, interpolator in enumerate(models,1):
                mhz=float(np.exp(interpolator(np.log(dist))))
                row[f"V{rank}_over_h_MHz"]=mhz
                row[f"V{rank}_over_hbar_rad_s"]=2*math.pi*1e6*mhz
        draws.append(row)
    assert handoff["counts"]==dict(draws=len(draws),initially_bound_pairs=bound_count,retained_pairs=len(kept_r))
    table(out / "70S_by_draw.csv",draws)
    return dict(**handoff["counts"],seed=handoff["seed"],sample_time_s=handoff["sample_time_s"],
                input_temperature_K=handoff["temperature_k"],retained_R_range_um=[min(kept_r),max(kept_r)],
                angles_to_z_deg=sorted(set(angle_z)),grid_range_um=[min(r),max(r)],direct_points=len(r),
                nominal=grid[3.6],overlap_grid_max_relative_change_rank1=cross,
                leave_one_interior_knot_out_max_relative_error=loo)


def loading(out, repo):
    from neutral_atom.layers.l2_preparation import statistics, week1, week2
    archived = repo / "results/week2/l2_preparation"
    machine = load(archived/"machine_week2.json")
    config = load(repo/"configs/knobs/l2_preparation_week2_statistics.json")
    source = load(repo/"results/aod-bench/L2/source_loading.json")
    zone=week1.zone_from_config(next(z for z in machine["zones"] if z["name"]=="reservoir"))
    base_seed=config["base_seed"]
    target=config["target_needed_atoms"]
    low=source["applied_load_per_atom"]
    p_values=config["p_load_values"]+[low]
    # Keep p04 exactly as published. Append the new source case after the eleven old points.
    selected = [p_values.index(0.5),len(p_values)-1]
    trials=[t for t in statistics.generate_trials(zone,p_values,config["n_trials"],base_seed,target)
            if t["p_index"] in selected]
    out.mkdir()
    checks=week2.write_trial_table(out,zone,trials,True)
    assert all(c["pass"] for c in checks.values())
    rows=read_rows(out/"loading_trials.csv")
    original=[t for t in read_rows(archived/"loading_trials.csv") if int(t["p_index"])==selected[0]]
    assert original==[t for t in rows if int(t["p_index"])==selected[0]]
    assert len({t["seed"] for t in rows})==len(rows)
    for index in selected:
        table(out/f"index_p{index:02}.csv",[t for t in rows if int(t["p_index"])==index])
    summaries=statistics.summarize_trials(trials,config["confidence_level"])
    table(out/"loading_summary.csv",summaries)
    return dict(base_seed=base_seed,original_baseline_rows_matched=len(original),
                source_per_site_probability=low,checks=checks,points=summaries)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    repo=ROOT
    dest=args.out.resolve()
    if dest.exists():
        raise FileExistsError(dest)
    sys.path.insert(0,str(repo/"code"))
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        out=Path(tmp)/"result"
        out.mkdir()
        gate=interactions(out,repo)
        loadings=loading(out/"loading",repo)
        cooling=load(repo/"results/week1/l2_preparation/preparation.json")["cooling"]
        cfg=load(repo/"configs/knobs/l2_preparation_week2_optimization.json")["tweezer"]
        hot=cooling["temperature_final_uK"]
        assert math.isclose(hot*1e-6,gate["input_temperature_K"])
        depths=cfg["depth_candidates_mK"]
        threshold=cfg["max_temperature_to_depth_ratio"]
        first_depth=min(d for d in depths if hot/(1000*d)<=threshold)
        temp=dict(equilibrium_uK=cooling["temperature_equilibrium_K"]*1e6,
                  relaxation_ms=cooling["temperature_evaluation_duration_ms"],
                  input_baseline_uK=hot,cold_comparison_uK=5,
                  comparison_fixed_depth_mK=1.0,hot_ratio_at_fixed_depth=hot/1000,
                  screening_threshold=threshold,first_passing_candidate_mK=first_depth,
                  hot_ratio_at_passing_depth=hot/(1000*first_depth))
        dump(out/"summary.json",dict(validation="physical_validation_pending",thermal=gate,
                                     temperature=temp,loading=loadings))
        out.rename(dest)


if __name__=="__main__":
    main()
