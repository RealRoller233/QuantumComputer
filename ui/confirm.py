"""Joint tuning and a final disjoint seed set for the published configurations."""
import random
from concurrent.futures import ProcessPoolExecutor
from ui.optimize import lab, run, search, BASE, ARRAY, setting


def confirm():
    folder = lab.ROOT/"runs/atomlab-search"
    full, fast, upgrade, array = lab.read(folder/"finalists.json")
    rng = random.Random(20261218)
    with ProcessPoolExecutor(max_workers=5) as pool:
        def fine(mode):
            return [dict(exposure=rng.choice([100,120,140,160,180] if mode==53 else [70,85,95,105,115]),
                         move=rng.choice([80,100,125,160,205]), **{
                         "camera.magnification": rng.choice([5,6,7,8]),
                         "camera.detuning_mhz": rng.choice([-3,-4,-5,-6]),
                         "lasers.local_imaging.waist_um":rng.choice([85,90,100,105]),
                         "lasers.local_imaging.power_mw":rng.choice([.002,.003,.004,.005]),
                         "control.raman_pulse_ns":rng.choice([98,99,100,101,102])})
                    for _ in range(25)]
        full = search(pool,folder,full,[("joint53",fine(53))])
        fast = setting(full, **{"timing.load_ms":fast["values"]["timing.load_ms"]})
        # Distinguish improvements requiring better optical components.
        extras = [{f"lasers.{name}.transmission":v} for name,v in
                  [("blue420",.51),("infrared1013",.61),("global_raman",.76),
                   ("local_raman",.64),("static_slm",.32),("moving_aod",.32)]]
        upgrade = search(pool,folder,upgrade,[("components",extras+[{"control.raman_efficiency":.82}])])
        array = search(pool,folder,array,[("joint70",fine(70))])
        profiles = dict(base53=BASE, best53=full, fast53=fast, upgrade53=upgrade,
                        base70=dict(ARRAY,cold=False), cold70=ARRAY, best70=array)
        lab.save(folder/"profiles.json", profiles)
        holdout(folder, pool, profiles)


def holdout(folder, pool, profiles):
    seeds = [1103, 2309, 4127, 5279, 6311]
    rows = run(pool,profiles.values(), seeds, 20000)
    if any("error" in row and not (row["params"] == profiles["base70"] and "CoverageError" in row["error"]) for row in rows):
        raise RuntimeError([row for row in rows if "error" in row])
    lab.save(folder/"holdout.json",dict(zip(profiles,[rows[i:i+len(seeds)] for i in range(0,len(rows),len(seeds))])))

if __name__ == "__main__":
    import sys
    if "--rerun" in sys.argv:
        folder = lab.ROOT/"runs/atomlab-search"
        with ProcessPoolExecutor(max_workers=5) as pool:
            holdout(folder,pool,lab.read(folder/"profiles.json"))
    else:
        confirm()
