"""Read back the C/E bench. Verify saved links, named components and timing in Blender."""
import json
from pathlib import Path

import bpy
from mathutils import Vector

root = Path(bpy.data.filepath).parent
read = lambda path: json.loads((root/path).read_text())
scene = bpy.data.scenes["01 Optical bench"]
bpy.context.window.scene = scene
scene.frame_set(0)
objects = scene.objects
routes = read("supply_map.json")
rays = read("L1/ray_paths.json")
power = read("L1/power_budget.json")["lasers"]
assert set(routes) == set(rays) == set(power) and len(routes)==13
for key, record in routes.items():
    assert record["module"] in objects and record["link"] in objects
    assert record["launch_m"] == rays[key]["vertices_m"][0]
    assert record["delivered_mw"] == power[key]["delivered_mw"]
    if key.startswith("mot_"):
        assert record["delivery"] in objects and "MOT port "+key in objects
    if key!="local_raman":
        assert key in objects and abs(objects[key]["power_w"]*1000-record["delivered_mw"]) < 1e-6
    else:
        assert "h-1" in objects
aliases = {"Glass vacuum cell / atoms":"Science cell and mount",
           "Raman fiber":"Raman fiber"}
components = {}
for item in read("L1/resolved_geometry.json")["components"]:
    name = item["label"]
    obj = objects[aliases.get(name,name)]
    if name not in ["Trapping objective","Imaging objective","AOD relay lens","Raman fiber"] and not name.endswith(" collimator"):
        assert (obj.location-Vector(item["xyz_m"])).length < 1e-6, name
    components[name] = obj.name
required = {
    "source":["Push collimator","Push beam","Rb dispenser sidearm","Laser repump",
              "Cooling and repump combiner"]+["Source MOT "+s for s in ("X+","X-","Z+","Z-")],
    "vacuum":["Vacuum gauge","Vacuum isolation valve","Ion pump","Differential pumping tube",
              "Science axial window","Science end window","Source end window"],
    "traps":["SLM active face","SLM relay doublet","RF transducer X","RF transducer Y"],
    "readout":["Emission filter","Tube lens","Sensor window","CMOS sensor","Collection axis"],
    "electronics":["Sequence FPGA","RF synthesizer","AOD amplifier","Laser lock","Camera acquisition",
                   "Coil current supply","Vacuum controller"]}
for names in required.values():
    for name in names:
        assert name in objects, name
frames = {}
for event in read("L1/optical_schedule.json")["events"]:
    frame = scene.timeline_markers[event["event_id"]].frame
    scene.frame_set(frame)
    active = {k for k in rays if k!="local_raman" and not objects[k].hide_render}
    if any(not o.hide_render and "rf_hz" in o for o in objects):
        active.add("local_raman")
    assert active == set(event["active_beams"]), (frame,active)
    assert (not objects["Push beam"].hide_render)==(event["kind"]=="load")
    assert (not objects["Collection axis"].hide_render)==(event["kind"]=="readout")
    frames[frame] = sorted(active)
scene.frame_set(0)
audit = dict(scenes={s.name:len(s.objects) for s in bpy.data.scenes},
             collections={c.name:len(c.objects) for c in scene.collection.children},
             components=components, systems=required, frames=frames, supply_channels=len(routes),
             scope="Object presence, selected centers, channel metadata and event visibility. No full collision test.")
(root/"assembly_check.json").write_text(json.dumps(audit,indent=2))
print(audit["scenes"],audit["collections"],len(components),len(routes),len(frames))
