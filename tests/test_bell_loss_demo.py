import csv
from collections import Counter
from pathlib import Path

import pytest

from neutral_atom.bell import success_interval
from neutral_atom.io import read

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT/"results/week2/bell_loss_aware"


def audit(name):
    directory = RESULT/name
    bell = read(directory/"bell.json")
    with (directory/"attempts.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == bell["attempts"]
    assert Counter(row["terminal_status"] for row in rows) == Counter(bell["terminal_counts"])
    observed = Counter(row["observed_z"] for row in rows if row["observed_z"])
    assert {bits: observed[bits] for bits in ("00", "01", "10", "11")} == bell["observed_z"]
    for row in rows:
        status = row["terminal_status"]
        if status in ("correct_parity", "wrong_parity"):
            assert row["loaded_q0q1"] == row["arrived_q0q1"] == row["readable_q0q1"] == "11"
            assert row["true_z"] in ("00", "01", "10", "11")
            expected = "correct_parity" if row["observed_z"] in ("00", "11") else "wrong_parity"
            assert status == expected
        else:
            assert not row["observed_z"]
        if status == "rearrangement_failed":
            assert row["loaded_q0q1"] == "11"
    correct = bell["terminal_counts"]["correct_parity"]
    valid = sum(bell["observed_z"].values())
    assert bell["full_success"] == success_interval(correct, len(rows))
    assert bell["conditional_success"] == (success_interval(correct, valid) if valid else None)
    assert bell["full_process_success_rate"] == pytest.approx(correct/len(rows))
    return bell


def test_baseline_matches_frozen_bell_result_and_success_denominators():
    bell = audit("baseline")
    frozen = read(ROOT/"results/week1/l4_gates/report.json")["bell"]
    assert bell == frozen
    assert bell["conditional_success"]["total"] == 89
    assert bell["full_success"]["total"] == 20000
    assert bell["conditional_success"]["rate"] > bell["full_process_success_rate"]
    assert "gate_leakage" in bell["terminal_counts"]
    assert bell["fidelity"] == pytest.approx(0.998550657684068)


def test_failed_arrival_conserves_attempts_without_inventing_conditioned_results():
    bell = audit("failed_arrival")
    assert bell["terminal_counts"]["rearrangement_failed"] == 94
    assert bell["terminal_counts"]["correct_parity"] == 0
    assert bell["conditional_success"] is None
    assert bell["full_process_success_rate"] == 0
    assert bell["logical_survival"] is None
    assert bell["fidelity"] is None and bell["xx"] is None
    report = read(RESULT/"failed_arrival/report.json")
    assert report["status"] == "rearrangement_failed"
    assert report["reason"] == "insufficient_atoms"


def test_failed_scenario_changes_only_the_arrival_input():
    baseline = read(ROOT/"configs/aod_bench.json")
    failed = read(ROOT/"configs/aod_bench_failed_arrival.json")
    assert failed.keys() == baseline.keys()
    assert {key for key in baseline if failed[key] != baseline[key]} == {"arrival"}
    assert failed["arrival"].endswith("arrival_failed.json")
