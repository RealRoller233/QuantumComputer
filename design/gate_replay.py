"""Second Blender scene. One display unit corresponds to one micrometre."""
import csv
import json
import math

import bpy
from mathutils import Vector


def ink(name, rgb):
    m = bpy.data.materials.new(name)
    m.diffuse_color = (*rgb, 1)
    m.use_nodes = True
    n = m.node_tree.nodes.new("ShaderNodeEmission")
    n.inputs[0].default_value = (*rgb, 1)
    m.node_tree.links.new(n.outputs[0], m.node_tree.nodes.get("Material Output").inputs[0])
    return m


def paint(name, mat):
    obj = bpy.context.object
    obj.name = name
    obj.data.materials.append(mat)
    return obj


def label(body, x, y, size, mat):
    bpy.ops.object.text_add(location=(x, y, .5))
    text = paint(body, mat)
    text.data.body = body
    text.data.size = size
    text.data.align_y = "CENTER"
    return text


def show(obj, start, stop):
    for frame, hidden in [(start-1, True), (start, False), (stop+1, True)]:
        obj.hide_render = obj.hide_viewport = hidden
        for key in ("hide_render", "hide_viewport"):
            obj.keyframe_insert(data_path=key, frame=frame)


def replay(run, rays):
    def read(name):
        return json.loads((run/name).read_text())

    events = read("L1/optical_schedule.json")["events"]
    states = {e["event_id"]: e["rho_real"] for e in read("L5/bell_state.json")["trace"]}
    initial = {a["atom_id"]: Vector(a["xyz_m"])*1e6 for a in read("L2/preparation.json")["atoms"]}
    final = {a["atom_id"]: Vector(a["xyz_m"])*1e6 for a in read("L3/gate_arrival.json")["atoms"]}
    with (run/"L3/trajectory.csv").open() as f:
        tracks = list(csv.DictReader(f))
    bpy.ops.scene.new(type="NEW")
    scene = bpy.context.scene
    scene.name = "02 Gate replay"
    scene.render.engine = "CYCLES"
    scene.cycles.samples = 4
    scene.view_settings.view_transform = "Standard"
    scene.render.resolution_x, scene.render.resolution_y = 1440, 900
    scene.render.resolution_percentage = 100
    scene.render.fps = 24
    scene.render.filepath = str(run/"gate_replay.png")
    bpy.ops.object.camera_add(location=(2, 0, 15))
    scene.camera = bpy.context.object
    scene.camera.data.type = "ORTHO"
    scene.camera.data.ortho_scale = 13
    scene.frame_start = 1
    navy = ink("Midnight", (.004, .012, .029))
    dim = ink("Grid", (.022, .056, .092))
    white = ink("Ice", (.82, .93, 1))
    grey = ink("Steel blue", (.27, .49, .66))
    mint = ink("Atoms", (.1, .94, .77))
    amber = ink("Address", (1, .44, .09))
    bpy.ops.mesh.primitive_plane_add(size=18, location=(2, 0, -1))
    paint("Backdrop", navy)
    for x in range(-4, 9):
        bpy.ops.mesh.primitive_cube_add(size=1, location=(x, 0, -.8))
        paint("Grid", dim).dimensions = (.009, 4.45, .01)
        label(str(x), x-.065, -2.38, .21, grey)
    label("x  /  µm", 7.42, -2.78, .22, grey)
    label("87Rb    /    GATE PLANE                                      EVENT REPLAY    /    TIME RESCALED",
          -4, 3.57, .245, grey)
    label("Logical populations   /   post-event", -4, -3.02, .225, grey)
    move = events[1]
    for atom, point in initial.items():
        bpy.ops.mesh.primitive_uv_sphere_add(radius=.16, location=point)
        ball = paint(atom, mint)
        ball["gate_xyz_um"] = list(final[atom])
        tag = label(atom, 0, 0, .26, white)
        tag.parent = ball
        tag.location = (-.14, -.46, .35)
        direction = (final[atom]-point).normalized()
        samples = [r for r in tracks if r["atom_id"] == atom]
        for i in range(61):
            t = move["start_s"] + i*move["duration_s"]/60
            j = next((k for k,r in enumerate(samples) if float(r["t_s"]) >= t),len(samples)-1)
            a,b = samples[max(0,j-1)],samples[j]
            u = (t-float(a["t_s"]))/(float(b["t_s"])-float(a["t_s"])) if j else 0.
            x = (1-u)*float(a["atom_along_path_m"])+u*float(b["atom_along_path_m"])
            ball.location = point + direction * (x*1e6)
            ball.keyframe_insert(data_path="location", frame=25+i)
        for k,e in enumerate(events[2:]):
            ball.location = (Vector(e["sites"][atom]["xyz_m"])*1e6
                             if e["kind"]=="h" else final[atom])
            for f in (86+24*k,109+24*k):
                ball.keyframe_insert(data_path="location", frame=f)
    frame = 1
    populations = [1., 0., 0., 0.]
    first_h = None
    for e in events:
        kind = e["kind"]
        end = frame + (60 if kind == "move" else 23)
        eid = e["event_id"]
        scene.timeline_markers.new(eid, frame=frame)
        title = label(eid.upper()+"    /    "+", ".join(e["atom_ids"]), -4, 2.91, .43, white)
        title["start_s"], title["duration_s"] = e["start_s"], e["duration_s"]
        show(title, frame, end)
        show(label(f'{e["duration_s"]*1e6:g} µs   /   '+ " + ".join(e["active_beams"]),
                   -4, 2.48, .235, grey), frame, end)
        if kind == "h":
            first_h = first_h or frame
            waist = Vector(e["waist_xyz_m"])*1e6
            radius = e.get("relay",rays["local_raman"])["waist_m"]*1e6
            waist.z = 0  # projection onto the displayed gate plane
            bpy.ops.mesh.primitive_torus_add(major_radius=radius, minor_radius=.016,
                                            major_segments=128, location=waist)
            show(paint("Raman waist 1/e²", amber), frame, end)
            angles = "      ".join(f'{a}   {math.degrees(s["angle_rad"]):.2f}°'
                                  for a,s in e["sites"].items())
            show(label(angles, 3.35, 2.99, .29, amber), frame, end)
            show(label("1/e² radius", -4, 1.74, .22, amber), frame, end)
        if eid in states:
            diag = [states[eid][j][j] for j in range(4)]
            populations = [v/sum(diag) for v in diag] if sum(diag) else diag
        for j, prob in enumerate(populations):
            show(label(f'|{j:02b}>    {prob:.2%}', -4+3.17*j, -3.53, .29, mint), frame, end)
        frame = end + 1
    scene.frame_end = frame-1
    scene.frame_set(first_h or 1)
    bpy.ops.render.render(write_still=True)
    for area in bpy.context.screen.areas:
        if area.type == "VIEW_3D":
            view = area.spaces.active
            view.region_3d.view_perspective = "CAMERA"
            view.shading.type = "SOLID"
            view.shading.light = "FLAT"
            view.shading.color_type = "MATERIAL"
            view.overlay.show_overlays = False
    bpy.ops.object.select_all(action="DESELECT")
