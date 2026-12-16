"""Render 1/e² envelope generators and check Raman rays against vertical supports."""
import json
import math

import bpy
from mathutils import Vector


def visibility(obj, frame, on):
    obj.hide_viewport = obj.hide_render = not on
    for key in ("hide_render", "hide_viewport"):
        obj.keyframe_insert(data_path=key, frame=frame)


def envelope(name, path, material, supports):
    curve = bpy.data.curves.new(name, "CURVE")
    curve.dimensions = "3D"
    curve.bevel_depth = .000095
    curve.bevel_resolution = 2
    obj = bpy.data.objects.new(name, curve)
    bpy.context.collection.objects.link(obj)
    curve.materials.append(material)
    points = path["surfaces"] + [{"xyz_m":path["waist_xyz_m"], "radius_m":path["waist_m"]}]
    margins = []
    for a,b in zip(points,points[1:]):
        origin, end = Vector(a["xyz_m"]), Vector(b["xyz_m"])
        axis = (end-origin).normalized()
        # Conservative capsule bound. The largest Gaussian radius is at an endpoint.
        radius = max(a["radius_m"], b["radius_m"])
        for label,x,y,z0,z1,r in supports:
            d = (end-origin).xy
            p = Vector((x,y))-origin.xy
            t = min(1,max(0,p.dot(d)/d.length_squared)) if d.length_squared else 0.
            dz = max(0.,min(origin.z,end.z)-z1,z0-max(origin.z,end.z))
            gap = math.hypot((p-t*d).length,dz)-r-radius
            if gap <= 0:
                raise ValueError(f"Raman path near {a['label']} obstructed by {label}")
            margins.append(gap)
        u = axis.cross(Vector((0,1,0))).normalized()
        v = axis.cross(u)
        for transverse in (u,-u,v,-v):
            line = curve.splines.new("POLY")
            line.points.add(48)
            for j,pt in enumerate(line.points):
                center = origin.lerp(end,j/48)
                q = complex(*a["q_m"]) + (center-origin).length
                w = math.sqrt(-path["wavelength_m"]/(math.pi*(1/q).imag))
                pt.co = (*(center+w*transverse),1.)
    obj["min_post_clearance_m"] = min(margins)
    obj["rf_hz"] = path["offsets_hz"]
    return obj


def add_relay(scene, run, events, supports, timed, material):
    material.node_tree.nodes.get("Principled BSDF").inputs["Emission Color"].default_value = (1,.23,.02,1)
    material.node_tree.nodes.get("Principled BSDF").inputs["Emission Strength"].default_value = 2.
    paths = {e["event_id"]:envelope(e["event_id"],e["relay"],material,supports)
             for e in events if "relay" in e}
    frame = 1
    for e in events:
        scene.timeline_markers.new(e["event_id"],frame=frame)
        for name,obj in timed:
            visibility(obj,0,True)
            visibility(obj,frame,name in e["active_beams"])
        for eid,obj in paths.items():
            visibility(obj,0,eid==next(iter(paths)))
            visibility(obj,frame,eid==e["event_id"])
        frame += 61 if e["kind"]=="move" else 24
    scene.frame_start = 0
    scene.frame_end = frame-1
    scene.frame_set(0)
    (run/"relay_clearance.json").write_text(json.dumps(
        {k:v["min_post_clearance_m"] for k,v in paths.items()},indent=2))
