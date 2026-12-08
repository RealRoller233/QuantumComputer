from neutral_atom.io import load,read
from neutral_atom.runner import events,execute
from neutral_atom.source import evaluate_source
from test_foundation import BASE


def test_source_acceptance_and_flight_delay(tmp_path):
    data=load(BASE.with_name("vacuum_apparatus.json"))
    config=dict(data["source"],samples=4096)
    schedule=events(data)
    def compute(name,config,schedule):
        return evaluate_source(tmp_path/name,config,data["geometry"],schedule,42)
    nominal=compute("base",config,schedule)
    narrow=compute("narrow",dict(config,tube_radius_m=.001),schedule)
    finer=compute("fine",dict(config,bore_samples=129),schedule)
    instant=compute("instant",config,[dict(schedule[0],duration_s=.001)])
    assert 0 < nominal["accepted_by_mot"] <= nominal["passed_bore"] <= nominal["samples"]
    assert narrow["accepted_by_mot"] < nominal["accepted_by_mot"]
    assert narrow["applied_load_per_atom"] < nominal["applied_load_per_atom"]
    assert abs(finer["accepted_by_mot"]-nominal["accepted_by_mot"]) <= 2
    assert instant["applied_load_per_atom"] == 0


def test_source_drives_bell_loading(tmp_path):
    out=tmp_path/"completed"
    report=execute(BASE.with_name("vacuum_apparatus.json"),out)
    record=read(out/"L2/source_loading.json")
    assert report["readout"]["model"]["load_per_atom"] == record["applied_load_per_atom"]
    assert record["applied_load_per_atom"] != read(out/"inputs/bell.json")["load_per_atom"]
    assert report["bell"]["terminal_counts"]["load_failed"] > .98 * report["bell"]["attempts"]
