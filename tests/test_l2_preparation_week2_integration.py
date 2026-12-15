import copy
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from neutral_atom.layers.l2_preparation import loading, statistics, week1, week2
from neutral_atom.layers.l3_rearrangement import week2_batch
from neutral_atom import io

MACHINE = json.loads((ROOT / "configs/machine/l2_preparation.json").read_text(encoding="utf-8"))


def _make_a_batch(root, n_trials=4):
    out = root / "a"
    out.mkdir()
    zone = loading.Zone("reservoir", 4, 4, 6.0, (0.0, 0.0))
    trials = statistics.generate_trials(zone, [0.5], n_trials, 9876, 4)
    trial_rows = []
    for trial in trials:
        path = out / "trials" / f"{trial['trial_id']}.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        loading.write_occupancy_csv(statistics.records_for_trial(zone, trial), path)
        row = statistics.public_trial_row(trial)
        row["occupancy_file"] = path.relative_to(out).as_posix()
        row["occupancy_sha256"] = week2.sha256(path)
        trial_rows.append(row)
    week1.write_csv(out / "loading_trials.csv", trial_rows)
    week2.write_json(out / "machine_week2.json", copy.deepcopy(MACHINE))
    week2.write_json(out / "preparation.json", {
        "schema": "neutral_atom/preparation-v2", "validation": "physical_validation_pending",
        "missing_sources": [],
    })
    week2.write_json(out / "report.json", {
        "status": "passed_with_warnings", "validation": "physical_validation_pending", "warnings": [],
    })
    week2.write_json(out / "batch_manifest.json", {
        "schema": "neutral_atom/a-week2-batch-v1", "run_id": "a-test", "demo_input": 0,
        "trial_table": "loading_trials.csv", "trial_digest": week2.trials_digest(trials),
        "p_load_values": [0.5], "n_trials_per_point": n_trials, "n_trials_total": n_trials,
    })
    return out, trials


def test_d_batch_consumes_public_a_files_and_preserves_unknowns(tmp_path):
    a_run, _ = _make_a_batch(tmp_path)
    out = tmp_path / "d"
    summary = week2_batch.run_batch(a_run, out)
    assert summary["schema"] == "neutral_atom/d-week2-rearrangement-summary-v1"
    assert summary["n_trials_total"] == 4
    [example] = summary["counterfactual_cases"]
    assert example["max_search_states"] == 1
    assert week2_batch.read_output_json(out / example["artifact"])["failure_reason"] == "search_limit_reached"
    assert summary["points"][0]["n_trials"] == 4
    assert summary["success_scope"] == "geometry_only"
    assert summary["ready_for_physical_gate"] is False
    assert summary["e_arrival_schema_compatible"] is False
    assert set(summary["missing_sources"]) >= {"transport_loss", "arrival_velocity", "residual_phase"}
    assert 0 <= summary["overall"]["rearrangement_success_rate"] <= 1
    with (out / "d_rearrangement_trials.csv").open(encoding="utf-8", newline="") as handle:
        import csv
        rows = list(csv.DictReader(handle))
    assert len(rows) == 4
    for row in rows:
        output = week2_batch.read_output_json(out / row["output_file"])
        assert output["demo_input"] == 0
        assert output["metrics"]["transport_duration_s"] is None
        assert output["metrics"]["loss_probability"] is None


def test_d_batch_rejects_changed_occupancy_using_independent_digest(tmp_path):
    a_run, _ = _make_a_batch(tmp_path)
    path = a_run / "trials" / "p00_t0000.csv"
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split(",")
    values = lines[1].split(",")
    values[header.index("occupied")] = str(1 - int(values[header.index("occupied")]))
    lines[1] = ",".join(values)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="摘要不匹配"):
        week2_batch.run_batch(a_run, tmp_path / "d")


def test_trial_table_checks_late_demo_and_duplicate_atom_id(tmp_path, monkeypatch):
    zone = loading.Zone("reservoir", 4, 4, 6.0, (0.0, 0.0))
    trials = statistics.generate_trials(zone, [1.0], 3, 123, 4)
    original = statistics.records_for_trial
    first_id = original(zone, trials[0])[0]["atom_id"]

    def corrupt_last_trial(zone, trial):
        records = original(zone, trial)
        if trial["trial_id"] == trials[-1]["trial_id"]:
            records[-1].update(demo_input=1, atom_id=first_id)
        return records

    monkeypatch.setattr(statistics, "records_for_trial", corrupt_last_trial)
    checks = week2.write_trial_table(tmp_path, zone, trials, write_occupancy=True)
    assert checks["formal_trials_not_demo"] == {
        "pass": False, "checked_trials": 3, "checked_sites": 48, "flagged_sites": 1,
    }
    assert checks["occupied_atom_ids_unique"] == {
        "pass": False, "occupied_sites": 48, "unique_ids": 47, "missing_ids": 0,
    }


@pytest.mark.parametrize("p_load", [0.0, 1.0])
def test_representative_e_input_uses_occupied_atoms_and_metre_coordinates(tmp_path, p_load):
    zone = loading.Zone("reservoir", 2, 2, 6.0, (3.0, -2.0))
    [trial] = statistics.generate_trials(zone, [p_load], 1, 99, 4)
    result = {"tweezer_candidates": [{"depth_mK": 1.0}], "selected": {"tweezer_depth_mK": 1.0},
              "method": "test"}
    directory = week2.write_d_input(tmp_path, "sample", zone, trial, MACHINE, {}, result, "test")
    path = directory / "e_preparation.json"
    projection = io.read(path)
    io.check("preparation", projection)
    assert io.read(directory / "manifest.json")["files"][path.name]["sha256"] == week2.sha256(path)
    atoms = io.index_atoms(projection)
    assert len(atoms) == trial["n_atoms"]
    for row in week1.read_csv(directory / "occupancy_initial.csv"):
        if row["occupied"] == "1":
            assert atoms[row["atom_id"]]["xyz_m"] == pytest.approx(
                [float(row[k]) * 1e-6 for k in ("x_um", "y_um", "z_um")], abs=1e-15)


def test_d_batch_trial_limit_is_explicit(tmp_path):
    a_run, _ = _make_a_batch(tmp_path)
    summary = week2_batch.run_batch(a_run, tmp_path / "d", max_trials_per_point=2)
    assert summary["n_trials_total"] == 2
    assert summary["max_trials_per_point"] == 2
    assert summary["points"][0]["n_trials"] == 2


def test_a_imports_d_summary_only_with_matching_digest(tmp_path):
    a_run, trials = _make_a_batch(tmp_path)
    d_out = tmp_path / "d"
    summary = week2_batch.run_batch(a_run, d_out)
    destination = tmp_path / "final-a"
    destination.mkdir()
    imported = week2.import_d_summary(destination, d_out / "d_rearrangement_summary.json", week2.trials_digest(trials))
    assert imported["n_trials_total"] == 4
    assert (destination / "d_rearrangement_summary.json").is_file()
    assert (destination / "d_artifacts" / "d_rearrangement_trials.csv").is_file()
    with pytest.raises(ValueError, match="哈希不匹配"):
        week2.import_d_summary(destination, d_out / "d_rearrangement_summary.json", "0" * 64)


def test_week2_plotting_entrypoint_requires_only_run_directory():
    import inspect
    from neutral_atom.layers.l2_preparation import week2_plots
    assert list(inspect.signature(week2_plots.make_plots).parameters) == ["out"]
