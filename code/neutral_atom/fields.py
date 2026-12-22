"""Paraxial Gaussian beams and DC filament coils in laboratory SI coordinates."""
import numpy as np

from .io import table, write

MU0_OVER_4PI = 1e-7


def unit(vector):
    value = np.asarray(vector, dtype=float)
    length = np.linalg.norm(value)
    if not np.isfinite(length) or length == 0:
        raise ValueError("expected finite nonzero direction")
    return value / length


def ray(beam):
    start = np.asarray(beam["launch_m"])
    direction = unit(beam["direction"])
    vertices = [start]
    for mirror in beam["mirrors"]:
        center = np.asarray(mirror["center_m"])
        normal = unit(mirror["normal"])
        cosine = direction @ normal
        if abs(cosine) < 1e-12:
            raise ValueError(f'{beam["id"]}: ray parallel to mirror')
        travel = (center-start) @ normal / cosine
        hit = start + travel*direction
        if travel <= 0 or np.linalg.norm(hit-center) > mirror["radius_m"]:
            raise ValueError(f'{beam["id"]}: ray misses mirror aperture')
        vertices.append(hit)
        start = hit
        direction -= 2*cosine*normal
    return np.array(vertices), direction


def irradiance(points, origin, direction, beam):
    offset = points-origin
    z = offset @ direction
    r = offset-z[:,None]*direction
    w0 = beam["waist_m"]
    zr = np.pi*w0**2/beam["wavelength_m"]
    w2 = w0**2 * (1+((z-beam["waist_distance_m"])/zr)**2)
    intensity = 2*beam["power_w"]/(np.pi*w2)*np.exp(-2*np.sum(r*r,axis=1)/w2)
    return np.where(z >= 0, intensity, 0.)


def magnetic_field(points, coils, segments):
    theta = (np.arange(segments)+0.5)*(2*np.pi/segments)
    field = np.zeros_like(points, dtype=float)
    for coil in coils:
        normal = unit(coil["normal"])
        basis = np.eye(3)[np.argmin(abs(normal))]
        u = unit(np.cross(normal,basis))
        v = np.cross(normal,u)
        radius = coil["radius_m"]
        wires = np.asarray(coil["center_m"]) + radius*(np.cos(theta)[:,None]*u
                                                       + np.sin(theta)[:,None]*v)
        dl = (2*np.pi*radius/segments)*(-np.sin(theta)[:,None]*u+np.cos(theta)[:,None]*v)
        # Use chunks so increasing the grid does not allocate points × segments at once.
        for start in range(0,len(points),256):
            delta = points[start:start+256,None,:]-wires
            norm = np.linalg.norm(delta,axis=2)
            if np.any(norm < radius*1e-6):
                raise ValueError("sample lies on ideal filament")
            integral = np.sum(np.cross(dl,delta)/norm[:,:,None]**3,axis=1)
            field[start:start+256] += MU0_OVER_4PI*coil["ampere_turns"]*integral
    return field


def evaluate(root, geometry, arrival, gate, subdir="L1"):
    outputs = root/subdir
    if "table" in geometry:
        bench = validate_table(geometry)
        write(outputs/"bench_dimensions.json",bench)
    axis = np.linspace(-geometry["halfspan_m"],geometry["halfspan_m"],geometry["samples"])
    x,z = np.meshgrid(axis,axis)
    grid = np.column_stack([x.ravel(),np.zeros(x.size),z.ravel()])
    atoms = arrival["atoms"] if arrival["success"] else []
    points = np.vstack([grid,np.asarray([a["xyz_m"] for a in atoms]).reshape(-1,3)])
    field = magnetic_field(points,geometry["coils"],geometry["segments"])
    focus_axis = np.linspace(-8e-6, 8e-6, 121)
    fx, fy = np.meshgrid(focus_axis,focus_axis)
    focus = np.column_stack([fx.ravel(),fy.ravel(),np.zeros(fx.size)])
    focal_beams = {}
    beams = {}
    paths = {}
    for beam in geometry["beams"]:
        if beam["id"] in beams:
            raise ValueError("duplicate beam id")
        if beam["id"] == "local_raman" and "raman_reference" in geometry:
            path = geometry["raman_reference"]
            vertices = np.array([s["xyz_m"] for s in path["surfaces"]])
            direction = np.asarray(path["final_direction"])
            beam = dict(beam, **path)
        else:
            vertices,direction = ray(beam)
        beams[beam["id"]] = irradiance(points,vertices[-1],direction,beam)
        if beam["role"] == "tweezer_demo":
            focal_beams[beam["id"]] = irradiance(focus,vertices[-1],direction,beam)
        paths[beam["id"]] = dict(vertices_m=vertices.tolist(),final_direction=direction.tolist(),
                                 waist_xyz_m=(vertices[-1]+direction*beam["waist_distance_m"]).tolist(),
                                 role=beam["role"], wavelength_m=beam["wavelength_m"],
                                 waist_m=beam["waist_m"], power_w=beam["power_w"])
    write(outputs/"ray_paths.json",paths)
    columns = ["x_m","y_m","z_m","bx_t","by_t","bz_t",*beams]
    values = np.column_stack([points,field,*beams.values()])
    table(outputs/"field_xz.csv",columns,(dict(zip(columns,row)) for row in values[:len(grid)]))
    files = ["ray_paths.json","field_xz.csv"]
    if focal_beams:
        names = ["x_m","y_m","z_m",*focal_beams]
        focal_values = np.column_stack([focus,*focal_beams.values()])
        table(outputs/"focal_xy.csv",names,(dict(zip(names,row)) for row in focal_values))
        files.append("focal_xy.csv")
    middle = len(grid)//2
    span = axis[1]-axis[0]
    half = len(axis)
    gradient = (field[middle+half,2]-field[middle-half,2])/(2*span)
    by_id = {a["atom_id"]:dict(zip(columns,row.tolist())) for a,row in zip(atoms,values[len(grid):])}
    gate_fields = {i:by_id[i] for i in gate["atom_ids"]} if atoms else {}
    summary = dict(source=geometry["source"],validation="physical_validation_pending",
                   intensity_unit="W/m^2", magnetic_unit="T", frame="lab_xyz_m",
                   gate_event_ref=gate["event_ref"] if atoms else None,
                   gate_site_fields=gate_fields, beam_paths=paths, mot_origin=dict(zip(columns,values[len(grid)//2].tolist())),
                   mot_axial_gradient_t_m=float(gradient), field_files=files)
    write(outputs/"calculated_fields.json",summary)
    return summary


def validate_table(geometry):
    table = geometry["table"]
    center = np.array(table["center_m"])
    half = np.array(table["size_m"])/2
    top = center[2]+half[2]
    components = []
    for component in geometry["components"]:
        location = np.asarray(component["xyz_m"])
        envelope = np.array(component["envelope_m"])/2
        if np.any(abs(location[:2]-center[:2])+envelope[:2] > half[:2]):
            raise ValueError(f'{component["label"]} projects outside optical table')
        if location[2]-envelope[2] < top:
            raise ValueError(f'{component["label"]} intersects optical table')
        components.append(dict(label=component["label"],height_above_table_m=float(location[2]-top),
                               bottom_clearance_m=float(location[2]-envelope[2]-top)))
    return dict(top_z_m=float(top), components=components,
                validation="bounding envelopes only; no mount or optical clearance validation")


def resolve_geometry(geometry):
    """Resolve bench-mounted mirrors before any ray, field or render uses them."""
    parts = {}
    for component in geometry.get("components",[]):
        label = component["label"]
        if label in parts:
            raise ValueError(f"duplicate component label: {label}")
        parts[label] = component
    beams = []
    for beam in geometry["beams"]:
        mirrors = []
        for mirror in beam["mirrors"]:
            if "component" in mirror:
                label = mirror["component"]
                if label not in parts:
                    raise ValueError(f'unknown mirror component: {label}')
                mirror = dict(mirror,center_m=parts[label]["xyz_m"])
            mirrors.append(mirror)
        if "launch_component" in beam:
            label = beam["launch_component"]
            if label not in parts:
                raise ValueError(f"unknown launch component: {label}")
            beam = dict(beam,launch_m=parts[label]["xyz_m"])
        beams.append(dict(beam,mirrors=mirrors))
    return dict(geometry,beams=beams)
