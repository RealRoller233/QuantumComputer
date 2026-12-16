"""Use Blender in background with a generated c_bench .blend loaded."""
import json
from pathlib import Path

import bpy

root = Path(bpy.data.filepath).parent
bench = bpy.data.scenes["01 Optical bench"]
gate = bpy.data.scenes["02 Gate replay"]
events = json.loads((root/"L1/optical_schedule.json").read_text())["events"]
for event in events:
    name = event["event_id"]
    frame = bench.timeline_markers[name].frame
    assert gate.timeline_markers[name].frame == frame
    bpy.context.window.scene = bench
    bench.frame_set(frame)
    paths = [o for o in bench.objects if "rf_hz" in o and not o.hide_render]
    assert [p.name for p in paths] == ([name] if event["kind"]=="h" else [])
    bpy.context.window.scene = gate
    gate.frame_set(frame)
    if paths:
        assert paths[0]["min_post_clearance_m"] > 0
        for atom,site in event["sites"].items():
            for actual,expected in zip(gate.objects[atom].location,site["xyz_m"]):
                assert abs(actual-expected*1e6) < 1e-6
    print(name,frame,"OK")
