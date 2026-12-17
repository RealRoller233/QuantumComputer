"""Presentation hardware for the C/E bench. SI coordinates. No new physics."""
import json
import bpy
from mathutils import Vector


def build(run, geometry, source, rays, timed, box, cylinder, ring, mats, top):
    steel, black, copper, glass, edge, blue, purple, teal, raman, imaging, mot = mats
    budget = json.loads((run/'L1/power_budget.json').read_text())['lasers']
    parts = {p['label']:Vector(p['xyz_m']) for p in geometry['components']}
    scene = bpy.context.scene
    routes = {}
    groups = {}

    def group(name):
        if name not in groups:
            groups[name] = bpy.data.collections.new(name)
            scene.collection.children.link(groups[name])
        return groups[name]

    def tag(obj, system, role="display"):
        obj["assembly_role"] = role
        for old in list(obj.users_collection):
            old.objects.unlink(obj)
        group(system).objects.link(obj)
        return obj

    def line(name, points, mat, width=.001):
        curve = bpy.data.curves.new(name,"CURVE")
        curve.dimensions = '3D'
        curve.bevel_depth = width
        curve.bevel_resolution = 2
        spline = curve.splines.new("BEZIER")
        spline.bezier_points.add(len(points)-1)
        for p,xyz in zip(spline.bezier_points,points):
            p.co = xyz
            p.handle_left_type = p.handle_right_type = 'AUTO'
        obj = bpy.data.objects.new(name,curve)
        scene.collection.objects.link(obj)
        curve.materials.append(mat)
        return obj

    # Chamber shells have visual access along X, Y and Z. Ports are symbolic.
    sys = "A1  Vacuum and source"
    for name,y,size in [('Source',source['source_xyz_m'][1],source['hardware']['source_cell_m']),
                        ('Science',source['science_xyz_m'][1],source['hardware']['science_cell_m'])]:
        dx,dy,dz = size
        for sign in (-1,1):
            z = sign*dz/2
            tag(ring(name+' axial flange',(0,y,z),(0,0,1),.011,.0014,steel),sys)
            tag(cylinder(name+' axial window',(0,y,z-.00035),(0,y,z+.00035),.010,glass),sys)
            for s in (-1,1):
                tag(box(name+' corner',(s*dx/2,y+sign*dy/2,0),(.003,.003,dz),steel,.0005),sys)
        end = y + (-1 if name=='Source' else 1)*dy/2
        tag(ring(name+' end port',(0,end,0),(0,1,0),.009,.001,steel),sys)
        tag(cylinder(name+' end window',(0,end-.0003,0),(0,end+.0003,0),.008,glass),sys)
    sy = source["source_xyz_m"][1]
    origin = Vector((0,sy,0))
    for axis in (0,2):
        for sign in (-1,1):
            v = Vector((0,0,0))
            v[axis] = sign
            name = 'Source MOT '+('X' if axis==0 else 'Z')+('+' if sign>0 else '-')
            a = origin+v*.066
            tag(cylinder(name+' head',a,a+.020*v,.008,black),sys)
            tag(ring(name+' QWP',a-.007*v,v,.007,.0013,steel),sys)
            beam = tag(cylinder(name,a,origin,.002,mot),sys)
            timed.append(('mot_x_m',beam))
            if axis==0:
                tag(cylinder(name+' stand',(.076*sign,sy,top),(.076*sign,sy,-.008),.003,steel),sys)
            else:
                tag(cylinder(name+' arm',(0,sy,sign*.075),(.055,sy+.022,sign*.075),.0025,steel),sys)
    tag(cylinder('Source head support',(.055,sy+.022,top),(.055,sy+.022,.076),.003,steel),sys)
    tag(cylinder('Push collimator',(0,sy-.105,0),(0,sy-.076,0),.008,black),sys)
    tag(cylinder('Push stand',(0,sy-.09,top),(0,sy-.09,-.008),.003,steel),sys)
    timed.append(('mot_x_m',tag(cylinder('Push beam',(0,sy-.076,0),(0,sy+.041,0),.0013,edge),sys)))
    tag(cylinder('Vacuum gauge tee',(0,-.274,0),(.046,-.274,0),.008,steel),sys)
    tag(cylinder('Vacuum gauge',(.046,-.274,-.012),(.046,-.274,.025),.014,black),sys)
    tag(ring('Gauge collar',(.046,-.274,.017),(0,0,1),.014,.002,steel),sys)
    tag(ring('Vacuum isolation valve',(0,-.313,0),(0,1,0),.020,.006,black),sys)
    tag(box('Valve actuator',(.035,-.313,0),(.041,.018,.024),steel),sys)

    sys = "C1  Laser supply and distribution"
    colors = dict(blue420=blue,infrared1013=purple,static_slm=teal,moving_aod=teal,
                  local_imaging=imaging,global_raman=raman)
    base = top+.007
    tag(box('Laser subplate',(-.235,-.271,top+.003),(.248,.355,.006),black),sys)
    for index,key in enumerate(['blue420','infrared1013','global_raman','local_imaging',
                                'static_slm','moving_aod','mot','repump','push']):
        y = -.122-index*.037
        z = base+.019
        mat = colors.get(key,mot)
        source_obj = tag(box('Laser '+key,(-.300,y,z),(.095,.028,.038),black,.003),sys)
        for j in range(5):
            tag(box(key+' heat sink',(-.334+.015*j,y,z+.020),(.005,.027,.004),steel,.0004),sys)
        tag(box(key+' stripe',(-.300,y-.012,z+.020),(.089,.003,.002),mat,.0004),sys)
        tag(cylinder(key+' isolator',(-.252,y,z),(-.227,y,z),.008,steel),sys)
        tag(ring(key+' HWP',(-.216,y,z),(1,0,0),.008,.0016,black),sys)
        tag(box(key+' AOM',(-.188,y,z),(.023,.021,.018),steel),sys)
        tag(cylinder(key+' coupling',(-.162,y,z),(-.139,y,z),.007,black),sys)
        for x in (-.239,-.216,-.188,-.151):
            tag(cylinder(key+' pedestal',(x,y,base),(x,y,z-.006),.0025,steel),sys)
        beam = tag(cylinder(key+' supply axis',(-.252,y,z),(-.140,y,z),.0009,mat),sys)
        timed.append((key if key in budget else 'mot_x_m',beam))
        keys = [k for k in budget if k.startswith('mot_')] if key=='mot' else [key]
        if key in ('mot','repump','push'):
            end = {'mot':(-.088,-.183,-.080),'repump':(-.088,-.198,-.080),
                   'push':(0,sy-.105,0)}[key]
        else:
            end = Vector(rays[key]['vertices_m'][0])
            if key in ('static_slm','moving_aod'):
                end = parts['SLM' if key=='static_slm' else 'Crossed moving AODs (X/Y)']
            else:
                end -= Vector(geometry_beam(geometry,key)['direction']).normalized()*.012
        if key=='push':
            guide = [(-.090,sy-.055,-.070),(-.045,sy-.115,-.038),(-.012,sy-.119,0)]
        else:
            guide = [(-.096,y+.013,-.075),(-.064,end[1]-.032,-.081)]
        route = tag(line(key+' fiber',[(-.139,y,z),(-.117,y,-.085),
                        *guide,end],mat),sys)
        for k in keys:
            if k in budget:
                routes[k] = dict(module=source_obj.name,link=route.name,**budget[k])
                source_obj["wavelength_nm"] = budget[k]["wavelength_nm"]
                source_obj["source_mw_per_channel"] = budget[k]["source_mw"]
    routes["local_raman"] = dict(module="795 nm laser module",link="Raman fiber",**budget["local_raman"])
    tag(box('Cooling and repump combiner',(-.083,-.190,-.080),(.026,.046,.023),black),sys)
    tag(cylinder('Distributor support',(-.083,-.190,top),(-.083,-.190,-.09),.004,steel),sys)
    for j,key in enumerate(k for k in budget if k.startswith('mot_')):
        endpoint = Vector(rays[key]['vertices_m'][0])
        port = (-.070,-.206+j*.006,-.080)
        lead = tag(line(key+' delivery',[port,(-.052,-.153+j*.006,-.065),
                   (-.024+j*.008,-.085,-.055+j*.017),endpoint],mot,.00055),sys)
        routes[key]["delivery"] = lead.name
    for j,point in enumerate([(-.086,sy,0),(.086,sy,0),(0,sy,.086),(0,sy,-.086)]):
        tag(line('Source delivery '+str(j),[(-.082,-.212,-.08),(-.079,-.326,-.065),
                   (point[0],sy+.032,point[2]),point],mot,.00065),sys)

    sys = "C3  Trap optics"
    slm = parts["SLM"]
    tag(box("SLM active face",slm-Vector((.0091,0,0)),(.0003,.018,.009),teal,.0001),sys)
    tag(ring("SLM relay stop",(.021,0,slm.z),(1,0,0),.005,.0008,black),sys)
    tag(cylinder("SLM relay doublet",(.020,0,slm.z),(.022,0,slm.z),.0048,glass),sys)
    tag(cylinder("SLM relay mount",(.021,0,top+.008),(.021,0,slm.z-.005),.002,steel),sys)
    for j,axis in enumerate("XY"):
        center = parts["Crossed moving AODs (X/Y)"]+Vector((.013,0,(j-.5)*.006))
        tag(box("RF transducer "+axis,center,(.002,.017,.004),copper,.0003),sys)
    for index,axis in enumerate("XYZ"):
        v = Vector((0,0,0))
        v[index]=1
        for sign in (-1,1):
            key = "mot_"+axis.lower()+("_m" if sign==1 else "_p")
            # Shared beam injection markers. The folded delivery system is not ray-traced.
            outlet = Vector(rays[key]["vertices_m"][0])
            obj = tag(ring("MOT port "+key,outlet,v,.0046,.00045,mot),sys,"nominal port")
            obj["beam_id"] = key
    sys = "E1  Fluorescence collection"
    a,b = parts["Imaging objective"],parts["CMOS camera"]
    axis = (b-a).normalized()
    for name,t,r,mat in [('Emission filter',.30,.0065,imaging),('Tube lens',.55,.0075,glass),
                         ('Sensor window',.80,.006,glass)]:
        center = a.lerp(b,t)
        tag(cylinder(name,center-.0006*axis,center+.0006*axis,r,mat),sys)
        tag(ring(name+' barrel',center,axis,r+.0008,.001,black),sys)
    for x in (-.010,.010):
        tag(cylinder('Camera cage',a+Vector((x,0,.006)),b+Vector((x,0,-.008)),.001,steel),sys)
    tag(box('CMOS sensor',b-axis*.0086,(.012,.009,.0005),purple,.0001),sys)
    for j in range(4):
        tag(box('CMOS cooling fin',(b.x-.0075+j*.005,b.y-.004,b.z+.009),(.0015,.014,.002),black,.0002),sys)
    sys = "C2  Timing and drive electronics"
    connectors = []
    for j,name in enumerate(['Sequence FPGA','RF synthesizer','AOD amplifier','Coil current supply',
                              'Laser lock','Camera acquisition','Vacuum controller']):
        y = -.335+.048*j
        z = top+.017
        tag(box(name,(.268,y,z),(.15,.042,.034),black,.003),sys)
        tag(box(name+' panel',(.268,y,z+.017),(.147,.039,.002),steel,.001),sys)
        tag(box(name+' display',(.287,y,z+.019),(.040,.019,.002),teal,.0005),sys)
        for k in range(3):
            tag(cylinder(name+' dial',(.218+k*.017,y,z+.018),(.218+k*.017,y,z+.024),.005,black),sys)
        connectors.append((.193,y,z))
    for j,end in enumerate([connectors[1],connectors[2],parts["Crossed moving AODs (X/Y)"],
                          (.035,0,.018),(-.300,-.122,base),b,(.046,-.274,.025)]):
        start = connectors[j]
        tag(line('Control cable '+str(j),[start,(.155,start[1],-.105),
                     (.13,end[1]-.045,-.094),end],copper if j==3 else black,.0015),sys)
    for name,endpoint in [("Raman drive",parts["Local Raman AOD"]),("SLM data",slm)]:
        tag(line(name,[connectors[2 if name=="Raman drive" else 0],(.165,.065,-.099),
                       (endpoint.x,.082,-.082),endpoint],black,.0012),sys)
    # Keep the whole assembly navigable by function.
    for obj in list(scene.objects):
        if "assembly_role" in obj or obj.type not in ('CURVE','MESH'):
            continue
        name = obj.name
        key = ("00  Table" if name.startswith(("Tapped","Optical breadboard")) else
               "A0  Vacuum train" if any(v in name.lower() for v in
               ("source","mot ","tube","pump","flange","bellows","science","cell","dispenser","vacuum")) else
               "E0  Camera" if any(v in name.lower() for v in ("camera","collection","imaging")) else
               "C0  Beam paths and optics")
        tag(obj,key,"existing")
    if set(routes)!=set(rays):
        raise ValueError("Missing supply link for configured beam")
    for key,entry in routes.items():
        entry['launch_m'] = rays[key]['vertices_m'][0]
        entry['role'] = rays[key]['role']
    (run/'supply_map.json').write_text(json.dumps(routes,indent=2))
    return routes


def geometry_beam(geometry,name):
    return next(b for b in geometry['beams'] if b['id']==name)
