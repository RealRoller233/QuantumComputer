from .io import read


def render(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    report = read(out/"report.json")
    if report.get("scope") in ("fixed_A_occupancy_model", "given_A_layout"):
        from .layers.l3_rearrangement.plot import plot_report

        plot_report(out/"L3"/"report.json", out/"L3"/"rearrangement.png")
    if "transport" in report:
        plot_transport(out, report, plt)
    if "fields" in report:
        plot_fields(out, report, plt)
    if "bell" in report:
        bell_summary(out, report)
    comparison = report.get("comparison")
    if report.get("qec_status") and comparison is None:
        return
    fig, ax = plt.subplots(figsize=(7.4, 4.4), layout="constrained")
    if comparison:
        for i, basis in enumerate("xz"):
            for j, key in enumerate(("encoded", "bare")):
                row = comparison["bases"][basis][key]
                low, high = row["wilson95"]
                x = i+(j-.5)*.32
                ax.bar(x, row["rate"], width=.30, color=["#356585","#c88946"][j],
                       label=key if i == 0 else None)
                ax.vlines(x, low, high, color="black")
        ax.set_xticks([0,1], ["X memory","Z memory"])
        ax.legend()
        ax.set_ylabel("Memory error probability (95% Wilson interval)")
        label = ("Conditional Pauli twirl; no leakage"
                 if report.get("qec_status") == "conditional_pauli_twirl_validated" else "Demo inputs")
        ax.set_title(f"{label} | d=3 | {comparison['rounds']} rounds\n"
                     f"{row['shots']:,} shots per group")
    else:
        ax.text(.1,.5,report.get("qec_status",report.get("reason","Unavailable")))
        ax.set_axis_off()
    fig.suptitle("Neutral atom foundation · physical validation pending")
    fig.savefig(out/"comparison.png", dpi=150)
    plt.close(fig)


def bell_summary(out, report):
    """Human-readable entry point generated entirely from persisted records."""
    bell = report["bell"]
    counts = bell["terminal_counts"]
    observed = bell["observed_z"]
    def rate(stats):
        if stats is None:
            return "无可用试验"
        low,high = stats["wilson95"]
        return (f'{stats["successes"]:,} / {stats["total"]:,} = {stats["rate"]:.2%}'
                f'（95% 区间 {low:.2%}–{high:.2%}）')
    lines = [
        "# 双原子 Bell 程序运行报告", "",
        "演示参数 · 物理验证待完成。目标态为 (|00⟩ + |11⟩)/√2。", "",
        "## 本次控制表", "",
        "|事件|动作|对象|起始时间（μs）|时长（μs）|",
        "|---|---|---|---:|---:|",
    ]
    for e in read(out/"control_table.json"):
        lines.append(f'|{e["event_id"]}|{e["kind"]}|{", ".join(e["atom_ids"])}|'
                     f'{e["start_s"]*1e6:.3f}|{e["duration_s"]*1e6:.3f}|')
    lines += ["","## 每次尝试停在哪里","","|终点|次数|","|---|---:|"]
    labels = {"load_failed":"装载不足","rearrangement_failed":"重排失败",
              "transport_loss":"搬运丢失","readout_loss":"读出丢失",
              "wrong_parity":"两原子可读，结果为 01 或 10",
              "correct_parity":"两原子可读，结果为 00 或 11"}
    if "gate_leakage" in counts:
        labels["gate_leakage"] = "门后泄漏出逻辑空间"
    if "transport_initially_unbound" in counts:
        if "insufficient_atoms" in counts:
            labels["insufficient_atoms"] = "装载原子数不足"
        labels["transport_initially_unbound"] = "热样本初始未同时束缚"
    lines += [f"|{label}|{counts[key]:,}|" for key,label in labels.items()]
    lines += ["", "## 怎样看成功率", "",
              "在两原子均可读的尝试中，符合目标 Z 奇偶性的比例为 "+rate(bell["conditional_success"])+"。",
              "", ("给定这次装载布局，计入搬运和读出损失后的比例为 "+rate(bell["given_layout_success"])+"。"
                   if "given_layout_success" in bell else "计入全部装载尝试后，这一比例为 "+rate(bell["full_success"])+"。"),
              "", "Z 基读数为 "+"，".join(f"{bits} 共 {count:,} 次" for bits,count in observed.items())+"。"]
    if bell["fidelity"] is not None:
        lines += ["",f'条件于成功到达门区且保留在逻辑空间内，模型给出读出前 Bell 保真度 {bell["fidelity"]:.4f}，'
                  f'XX 关联 {bell["xx"]:.4f}。以上两项由密度矩阵计算。']
    lines += ["","[逐次试验记录](L5/attempts.csv) · [保存的输入](inputs/bundle.json) · [机器可读报告](report.json)"]
    (out/"Bell运行报告.md").write_text("\n".join(lines)+"\n",encoding="utf-8")


def plot_fields(out, report, plt):
    import numpy as np

    paths = read(out/"L1"/"ray_paths.json")
    geom = read(out/"inputs"/"geometry.json")
    if "components" in geom:
        plot_layout(out,geom,paths,plt)
        if any("envelope_m" in c for c in geom["components"]):
            plot_envelopes(out, geom, paths, plt)
    fig, axes = plt.subplots(1,3,figsize=(13.5,4),layout="constrained")
    layout, magnetic, focal = axes
    styles = {"mot":"#994c2b", "rydberg_demo":"#4263ac", "tweezer_demo":"#2b8365"}
    seen = set()
    for path in paths.values():
        role = path["role"]
        vertices = np.asarray(path["vertices_m"])
        end = np.asarray(path["waist_xyz_m"]) + .01*np.asarray(path["final_direction"])
        points = np.vstack([vertices,end])*1e3
        layout.plot(points[:,0],points[:,2],color=styles.get(role,"#444444"),
                    label=role if role not in seen else None,alpha=.75)
        seen.add(role)
    for coil in geom["coils"]:
        x,_,z = np.array(coil["center_m"])*1e3
        r = coil["radius_m"]*1e3
        layout.scatter([x-r,x+r],[z,z],marker="s",color="#5d5266",s=15)
    layout.set(title="Optical axes and coil cross-sections",xlabel="x (mm)",ylabel="z (mm)")
    layout.set_aspect("equal")
    layout.legend(fontsize=8)
    grid = np.genfromtxt(out/"L1"/"field_xz.csv",delimiter=",",names=True)
    shape = (geom["samples"],)*2
    extent = 1e3*np.ptp(grid["x_m"])/2
    mag = np.sqrt(grid["bx_t"]**2+grid["by_t"]**2+grid["bz_t"]**2)*1e4
    im = magnetic.imshow(mag.reshape(shape),origin="lower",extent=[-extent,extent]*2)
    magnetic.set(title="MOT magnetic field, y = 0",xlabel="x (mm)",ylabel="z (mm)")
    fig.colorbar(im,ax=magnetic,label="|B| (G)")
    focus_file = out/"L1"/"focal_xy.csv"
    if focus_file.exists():
        grid = np.genfromtxt(focus_file,delimiter=",",names=True)
        total = sum(grid[key] for key in grid.dtype.names[3:])
        side = int(np.sqrt(len(grid)))
        im = focal.imshow(total.reshape((side,side))/1e9,origin="lower",extent=[-8,8]*2)
        for sample in report["fields"]["gate_site_fields"].values():
            focal.scatter(sample["x_m"]*1e6,sample["y_m"]*1e6,facecolors="none",edgecolors="white")
        focal.set(title="Tweezer irradiance, z = 0",xlabel="x (µm)",ylabel="y (µm)")
        fig.colorbar(im,ax=focal,label="Σ I (GW/m²)")
    else:
        focal.set_axis_off()
    fig.suptitle("Illustrative geometry • computed fields • physical validation pending")
    fig.savefig(out/"apparatus_fields.png",dpi=150)
    plt.close(fig)


def plot_layout(out, geom, paths, plt):
    import numpy as np

    figure, panels = plt.subplots(1,2,figsize=(13,6),layout="constrained")
    colors = {"rydberg_demo":"#285d9f","raman":"#aa5331",
              "imaging":"#ad3481","tweezer_demo":"#178158"}
    for panel,(vertical,label) in zip(panels,[(2,"Side projection"),(1,"Top projection")]):
        for name,path in paths.items():
            role = path["role"]
            if role == "mot":
                continue
            coords = np.vstack([path["vertices_m"],path["waist_xyz_m"]])*1e3
            panel.plot(coords[:,0],coords[:,vertical],color=colors.get(role,"#8451a3"),label=name,alpha=.78)
        for component in geom["components"]:
            x, y, z = np.array(component["xyz_m"])*1e3
            horizontal_axis = z if vertical == 2 else y
            panel.plot(x,horizontal_axis,"k.",ms=5)
            if vertical == 2:
                left = component["label"] in {"Glass vacuum cell / atoms","Local Raman AOD"}
                panel.annotate(component["label"],(x,horizontal_axis),
                               xytext=(-4 if left else 4,5),ha="right" if left else "left",
                               textcoords="offset points",fontsize=8)
        components = {c["label"]: c["xyz_m"] for c in geom["components"]}
        collection = ["Glass vacuum cell / atoms","Imaging objective","CMOS camera"]
        if vertical == 2 and all(name in components for name in collection):
            route = np.array([components[name] for name in collection])*1e3
            panel.plot(route[:,0],route[:,2],":",color=colors["imaging"],label="collection axis")
        panel.set(title=label,xlabel="x (mm)",ylabel=f'{"z" if vertical==2 else "y"} (mm)')
        panel.set_aspect("equal")
        panel.grid(alpha=.2)
    panels[1].legend(fontsize=8,loc="upper left")
    figure.suptitle("Paper-inspired optical routing | local illustrative dimensions")
    figure.savefig(out/"optical_layout.png",dpi=150)
    plt.close(figure)


def plot_transport(out, report, plt):
    import numpy as np

    samples = np.genfromtxt(out/"L3"/"trajectory.csv",delimiter=",",names=True,dtype=None,
                           encoding="utf-8")
    fig, (route, lag) = plt.subplots(2,1,sharex=True,figsize=(7.4,5.2),layout="constrained")
    t0 = samples["t_s"].min()
    gate_time = (report["transport"]["gate_time_s"]-t0)*1e6
    for atom_id, info in report["transport"]["atoms"].items():
        if not info["path_length_m"]:
            continue
        data = samples[samples["atom_id"]==atom_id]
        local_time = (data["t_s"]-t0)*1e6
        route.plot(local_time,data["center_along_path_m"]*1e6,":",label=f"{atom_id} trap center")
        route.plot(local_time,data["atom_along_path_m"]*1e6,label=f"{atom_id} atom")
        lag.plot(local_time,data["offset_along_path_m"]*1e9,label=atom_id)
    for ax in (route,lag):
        ax.axvline(gate_time,color="#555555",linestyle="--",label="CZ start")
        ax.legend()
    route.set_ylabel("Distance along route (µm)")
    lag.set(xlabel="Time since move start (µs)",ylabel="Atom − trap center (nm)")
    fig.suptitle("Moving Gaussian tweezer | cold-center reference")
    fig.savefig(out/"transport.png",dpi=150)
    plt.close(fig)


def plot_envelopes(out, geom, paths, plt):
    from itertools import product
    import numpy as np

    fig = plt.figure(figsize=(10,7),layout="constrained")
    ax = fig.add_subplot(projection="3d")
    corners = np.array(list(product((-1,1),repeat=3)))
    for component in geom["components"]:
        if "envelope_m" not in component:
            continue
        center = np.asarray(component["xyz_m"])*1e3
        vertices = center+corners*np.asarray(component["envelope_m"])*500
        for i, first in enumerate(vertices):
            for j, second in enumerate(vertices[i+1:],start=i+1):
                if np.count_nonzero(corners[i]!=corners[j]) == 1:
                    ax.plot(*np.array([first,second]).T,color="#667581",alpha=.43)
        label = component["label"]
        if label in ("Glass vacuum cell / atoms","CMOS camera","Trapping objective",
                     "Imaging objective","Address AOD","Moving AOD","Crossed moving AODs (X/Y)","SLM"):
            ax.text(*center,label,fontsize=8)
    colors = {"rydberg_demo":"#315b9e","address":"#925aa7","raman":"#bc683d",
              "imaging":"#ad3481","tweezer_demo":"#21866b"}
    shown = set()
    for path in paths.values():
        role = path["role"]
        if role not in colors:
            continue
        points = np.vstack([path["vertices_m"],path["waist_xyz_m"]])*1e3
        ax.plot(*points.T,color=colors[role],lw=1.8,label=role if role not in shown else None)
        shown.add(role)
    if "table" in geom:
        bench = geom["table"]
        center = np.array(bench["center_m"])*1e3
        half = np.array(bench["size_m"])*500
        top = center[2]+half[2]
        # Show the central portion so bench scale does not obscure the optical train.
        dx,dy = np.minimum(half[:2],[105,62])
        xx,yy = np.meshgrid([center[0]-dx,center[0]+dx],[center[1]-dy,center[1]+dy])
        ax.plot_surface(xx,yy,np.full_like(xx,top),color="#8497a6",alpha=.28)
        ax.text(center[0]-dx,center[1]-dy,top,"Optical table (cropped view)",fontsize=8)
        for c in geom["components"]:
            if c["label"] in {"Crossed moving AODs (X/Y)","Local Raman AOD","SLM"}:
                x,y,z = np.array(c["xyz_m"])*1e3
                bottom = z-c["envelope_m"][2]*500
                ax.plot([x,x],[y,y],[top,bottom],color="#596771",lw=2,alpha=.7)
    ax.set(xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",
           title="Conceptual component envelopes and optical axes")
    ax.set_box_aspect([1.2,.65,1.35])
    ax.view_init(elev=23,azim=-55)
    ax.legend(loc="upper left",fontsize=8)
    fig.savefig(out/"apparatus_3d.png",dpi=150)
    plt.close(fig)
