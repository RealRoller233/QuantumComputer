"""Follow-up local search; hardware upgrade scenario kept separate."""
from concurrent.futures import ProcessPoolExecutor

from ui.optimize import lab, setting, run, score, search


def refine():
    folder = lab.ROOT/"runs/atomlab-search"
    full = lab.read(folder/"best53.json")
    array = lab.read(folder/"best70.json")
    with ProcessPoolExecutor(max_workers=5) as pool:
        grid = [(f"lasers.{name}.waist_um", sizes)
                for name,sizes in [("blue420",[11.9,12.1]),("infrared1013",[14.9,15.1]),
                                   ("local_imaging",[90,110]),("global_raman",[980,1020]),
                                   ("local_raman",[1.98,2.04])]]
        full = search(pool,folder,full,[
            ("beam", [{k:v} for k,choices in grid for v in choices]),
            ("source_fine", [{"source.speed_y_m_s":v,"timing.load_ms":t}
                             for v in [16.5,17,17.5,18] for t in [1200,1500]]),
            ("pixel_fine", [dict(exposure=t, **{"camera.magnification":m})
                            for m in [6,7,8,9,10] for t in [130,150,170,190]])])
        candidates = [setting(full, **{"timing.load_ms":t}) for t in
                      [120,200,300,400,500,600,700,800,900,1000,1200,1500]]
        rows = run(pool,candidates,[42],4000)
        lab.save(folder/"speed.json", rows)
        fast = max(rows,key=lambda r:score(r)/r["params"]["values"].get("timing.load_ms",120))["params"]
        upgrade = search(pool,folder,full,[("upgrade",[
            {"lasers."+k+".transmission":.85 for k in ["mot_each","local_imaging"]} |
            {"camera.qe":.9, "camera.read_noise_e":.25,"camera.transmission":.85,
             "camera.background_photons_px_s":50,"traps.capture_temperature_uk":100,
             "exposure":t} for t in [80,100,120,140]])])
        array = search(pool,folder,array,[
            ("array_fine", [dict(exposure=t, **{"camera.magnification":m})
                            for m in [6,7,8,9] for t in [95,110,125,140]]),
            ("array_beams", [{k:v} for k,choices in grid[2:] for v in choices])])
        configs = [full,fast,upgrade,array]
        lab.save(folder/"finalists.json",configs)
        rows = run(pool,configs,[91,173,269],20000)
        lab.save(folder/"refined.json",rows)
        print([(r.get("rate"),r.get("error")) for r in rows])


if __name__ == "__main__":
    refine()
