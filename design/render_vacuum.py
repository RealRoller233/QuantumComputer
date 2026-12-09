"""Build Blender scene from one saved vacuum-apparatus run.

blender -b -t 4 -P design/render_vacuum.py -- results/vacuum-apparatus
"""
import json
import math
from pathlib import Path
import sys

import bpy
from mathutils import Vector

run = Path(sys.argv[sys.argv.index("--")+1]).resolve()
resolved = run/"L1"/"resolved_geometry.json"
geometry = json.loads((resolved if resolved.exists() else run/"inputs"/"geometry.json").read_text())
source = json.loads((run/"inputs"/"source.json").read_text())
rays = json.loads((run/"L1"/"ray_paths.json").read_text())
bpy.ops.object.select_all(action="SELECT")
bpy.ops.object.delete(use_global=False)


def material(name, color, metal=0, roughness=.35):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*color,1)
    mat.use_nodes = True
    nodes = mat.node_tree.nodes
    n = next((node for node in nodes if node.type=="BSDF_PRINCIPLED"),None)
    if n is None:
        n = nodes.new("ShaderNodeBsdfPrincipled")
    output = next((node for node in nodes if node.type=="OUTPUT_MATERIAL"),None)
    if output is None:
        output = nodes.new("ShaderNodeOutputMaterial")
    output.is_active_output = True
    mat.node_tree.links.new(n.outputs["BSDF"],output.inputs["Surface"])
    n.inputs["Base Color"].default_value = (*color,1)
    n.inputs["Metallic"].default_value = metal
    n.inputs["Roughness"].default_value = roughness
    return mat


steel = material("Brushed stainless",(.39,.45,.5),.78,.25)
black = material("Anodized black",(.035,.044,.057),.48,.39)
bench = material("Optical bench",(.075,.11,.16),.18,.64)
copper = material("Coil winding",(.47,.14,.055),.6)
glass = material("Viewport blue",(.07,.27,.38),.46,.18)
edge = material("Atomic path",(.95,.35,.045),0)
blue = material("Gate beam 420",(.07,.25,.92))
purple = material("Infrared path (false color)",(.66,.12,.63))
teal = material("Trap axes (false color)",(.025,.67,.49))
raman = material("Raman axes (false color)",(.72,.25,.035))
imaging = material("Imaging path (false color)",(.56,.07,.20))
mot = material("MOT (false color)",(.75,.19,.12))


def assign(obj,name,mat):
    obj.name=name
    obj.data.materials.append(mat)
    return obj


def box(name,center,size,mat,bevel=.001):
    bpy.ops.mesh.primitive_cube_add(size=1,location=center)
    obj=bpy.context.object
    obj.dimensions=size
    bpy.ops.object.transform_apply(location=False,rotation=False,scale=True)
    if bevel:
        mod=obj.modifiers.new("Rounded edges","BEVEL")
        mod.width=bevel
        mod.segments=3
        obj.modifiers.new("Face normals","WEIGHTED_NORMAL")
    return assign(obj,name,mat)


def cylinder(name,start,end,radius,mat):
    a,b=Vector(start),Vector(end)
    direction=b-a
    bpy.ops.mesh.primitive_cylinder_add(vertices=40,radius=radius,depth=direction.length,location=(a+b)/2)
    obj=bpy.context.object
    obj.rotation_euler=direction.to_track_quat("Z","Y").to_euler()
    for polygon in obj.data.polygons:
        if len(polygon.vertices)==4:
            polygon.use_smooth=True
    return assign(obj,name,mat)


def ring(name,center,axis,major,minor,mat):
    bpy.ops.mesh.primitive_torus_add(major_radius=major,minor_radius=minor,location=center)
    obj=bpy.context.object
    obj.rotation_euler=Vector(axis).to_track_quat("Z","Y").to_euler()
    for f in obj.data.polygons:
        f.use_smooth=True
    return assign(obj,name,mat)


def flange(name,y,radius):
    cylinder(name,(0,y-.004,0),(0,y+.004,0),radius,steel)
    for j in range(8):
        angle=math.tau*j/8
        x,z=.8*radius*math.cos(angle),.8*radius*math.sin(angle)
        cylinder(name+" bolt",(x,y-.0055,z),(x,y+.0055,z),.0017,black)


table=geometry["table"]
top=table["center_m"][2]+table["size_m"][2]/2
box("Optical breadboard",table["center_m"],table["size_m"],bench,.009)
# A subset of mounting-hole markers keeps the scene lightweight.
pitch=table["hole_pitch_m"]
for i in range(-12,13):
    for j in range(-14,15):
        x,y=i*pitch,table["center_m"][1]+j*pitch
        cylinder("Tapped hole marker",(x,y,top+.00005),(x,y,top+.00015),.0018,black)
src_y=source["source_xyz_m"][1]
science_y=source["science_xyz_m"][1]
inlet,outlet=source["tube_faces_y_m"]
hardware=source["hardware"]
box("Rb vapor / 2D MOT body",(0,src_y,0),hardware["source_cell_m"],steel,.008)
box("Science cell and mount",(0,science_y,0),hardware["science_cell_m"],steel,.005)
for y,name,diameter in [(src_y,"2D MOT",hardware["viewport_outer_radius_m"]),(science_y,"Science",.016)]:
    for sign in (-1,1):
        x=sign*hardware["source_cell_m" if y==src_y else "science_cell_m"][0]/2
        cylinder(name+" side viewport bezel",(x-sign*.003,y,0),(x+sign*.006,y,0),diameter,steel)
        cylinder(name+" viewport",(x+sign*.006,y,0),(x+sign*.0068,y,0),diameter*.76,glass)
    box(name+" baseplate",(0,y,top+.004),(.10,.083,.008),black)
    for x in (-.037,.037):
        cylinder(name+" support",(x,y,top+.008),(x,y,-.025 if y==src_y else -.01),.0065,steel)
    for z in ((-.042,.042) if y==src_y else (-.018,.018)):
        ring(name+" coil",(0,y,z),(0,0,1),.031 if y==src_y else .035,.0034,copper)

def hollow_tube(name,y0,y1,inner,outer,mat):
    n=48
    vertices=[(r*math.cos(math.tau*i/n),y,r*math.sin(math.tau*i/n))
              for y,r in [(y0,outer),(y1,outer),(y1,inner),(y0,inner)] for i in range(n)]
    faces=[(j*n+i,j*n+(i+1)%n,((j+1)%4)*n+(i+1)%n,((j+1)%4)*n+i)
           for j in range(4) for i in range(n)]
    mesh=bpy.data.meshes.new(name)
    mesh.from_pydata(vertices,[],faces)
    obj=bpy.data.objects.new(name,mesh)
    bpy.context.collection.objects.link(obj)
    return assign(obj,name,mat)


hollow_tube("Differential pumping tube",inlet,outlet,source["tube_radius_m"],
            hardware["tube_outer_radius_m"],steel)
for name,start,end in [("Source vacuum coupling",src_y+hardware["source_cell_m"][1]/2-.002,inlet),
                       ("Science vacuum coupling",outlet,science_y-hardware["science_cell_m"][1]/2+.002)]:
    hollow_tube(name,start,end,source["tube_radius_m"],hardware["tube_outer_radius_m"],steel)
for y,name,radius in [(src_y+.039,"Source flange",.027),(inlet,"Inlet aperture flange",.026),
                      (outlet,"Outlet aperture flange",.026),(science_y-.026,"Science flange",.025)]:
    flange(name,y,radius)
bellow_y=(inlet+outlet)/2
for j in range(13):
    ring("Bellows convolution",(0,bellow_y+(j-6)*.003,0),(0,1,0),.017,.0015,steel)
pump_y=outlet-.031
cylinder("Ion pump branch",(0,pump_y,0),(.064,pump_y,0),.010,steel)
box("Ion pump",(.073,pump_y,.008),(.045,.062,.065),black)
cylinder("Rb dispenser sidearm",(.033,src_y,.015),(.080,src_y,.035),.008,steel)
for c in geometry["components"]:
    name=c["label"]
    if name=="Glass vacuum cell / atoms":
        continue
    x,y,z=c["xyz_m"]
    dx,dy,dz=c["envelope_m"]
    if "objective" in name or "relay lens" in name:
        for j,r in enumerate((1,.85,.65)):
            bottom=z-dz/2+j*dz/3
            cylinder(name,(x,y,bottom),(x,y,bottom+dz/3),dx*r/2,black if j!=1 else steel)
    elif name.endswith("collimator"):
        prefix = name.removesuffix(" collimator")
        ray = rays[prefix]
        vector = Vector(ray["vertices_m"][1] if len(ray["vertices_m"])>1 else ray["waist_xyz_m"])-Vector((x,y,z))
        axis = vector.normalized()
        center = Vector((x,y,z))
        cylinder(name,center-axis*.012,center+axis*.006,.007,black)
        cylinder(name+" nose",center+axis*.006,center+axis*.009,.005,steel)
    else:
        box(name,(x,y,z),(dx,dy,dz),steel if "camera" in name else black)
    if name.endswith("collimator") or name in {"SLM","Local Raman AOD","Crossed moving AODs (X/Y)","Side PBS","Side dichroic"}:
        cylinder(name+" post",(x,y,top),(x,y,z-dz/2),.003,steel)

# The auxiliary line below the metal housing identifies the source-to-science axis in the render.
z_indicator=.028
cylinder("40 cm atomic-beam dimension indicator",(0,src_y,z_indicator),(0,science_y,z_indicator),.0009,edge)
for y in (src_y,science_y):
    cylinder("Dimension witness",(0,y,.008),(0,y,z_indicator+.005),.0006,edge)
role_material = dict(rydberg_demo=purple,tweezer_demo=teal,raman=raman,imaging=imaging,mot=mot)
for name,path in rays.items():
    mat = blue if name=="blue420" else role_material.get(path["role"])
    if mat is None:
        continue
    points=path["vertices_m"]+[path["waist_xyz_m"]]
    for a,b in zip(points,points[1:]):
        if (Vector(a)-Vector(b)).length>.00001:
            cylinder(name,a,b,.0008,mat)

# Camera collection is a geometric axis; it is distinct from the illumination beam.
parts = {c["label"]:c["xyz_m"] for c in geometry["components"]}
collection = [source["science_xyz_m"],parts["Imaging objective"],parts["CMOS camera"]]
for a,b in zip(collection,collection[1:]):
    cylinder("Collection axis",a,b,.00045,imaging)
# Two rear posts keep the collection axis and lower relay face accessible.
for x in (-.032,.031):
    cylinder("Science frame upright",(x,.038,top),(x,.038,.080),.0042,steel)
box("Camera mounting crossbar",(0,.024,.074),(.082,.042,.005),black)

scene=bpy.context.scene
target=Vector((0,-.16,-.040))
bpy.ops.object.camera_add(location=(.83,-.76,.63))
cam=bpy.context.object
cam.rotation_euler=(target-cam.location).to_track_quat("-Z","Y").to_euler()
cam.data.type="ORTHO"
cam.data.ortho_scale=1.02
scene.camera=cam
for location,power,size in [((.45,-.48,.65),70, .55),((-.50,-.1,.38),45,.45),((.1,.34,.44),60,.35)]:
    bpy.ops.object.light_add(type="AREA",location=location)
    lamp=bpy.context.object
    lamp.rotation_euler=(target-lamp.location).to_track_quat("-Z","Y").to_euler()
    lamp.data.energy=power
    lamp.data.shape="DISK"
    lamp.data.size=size
scene.world.color=(.09,.09,.09)
scene.view_settings.exposure=-.7
labels=material("Diagram labels",(.48,.75,.94))
for caption,location in [("Rb source  /  2D MOT",(.045,src_y-.075,.010)),
                          (f"{(science_y-src_y)*1e3:.0f} mm source to science",(.008,(src_y+science_y)/2-.02,.052)),
                          ("Science cell  /  3D MOT",(.006,science_y+.01,.115))]:
    bpy.ops.object.text_add(location=location)
    label=bpy.context.object
    label.rotation_euler=cam.rotation_euler
    label.data.body=caption
    label.data.size=.016
    label.data.align_x="CENTER"
    assign(label,caption,labels)
scene.render.engine="CYCLES"
scene.cycles.samples=12
scene.cycles.use_denoising=True
scene.render.resolution_x=1440
scene.render.resolution_y=950
scene.render.resolution_percentage=100
scene.render.image_settings.file_format="PNG"
scene.render.filepath=str(run/"vacuum_bench.png")
bpy.context.preferences.filepaths.save_version = 0
bpy.ops.wm.save_as_mainfile(filepath=str(run/"vacuum_bench.blend"),compress=True)
bpy.ops.render.render(write_still=True)

if (run/"L1"/"resolved_geometry.json").exists():
    for obj in scene.objects:
        if obj.type=="FONT":
            obj.hide_render=True
    camera_target=Vector((0,0,-.018))
    cam.location=(.27,.39,.21)
    cam.rotation_euler=(camera_target-cam.location).to_track_quat("-Z","Y").to_euler()
    cam.data.ortho_scale=.34
    scene.render.filepath=str(run/"science_optics.png")
    bpy.ops.render.render(write_still=True)
