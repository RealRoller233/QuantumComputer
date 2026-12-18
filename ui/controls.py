"""Editable controls shared by the inspector and the run validator."""
import json
from pathlib import Path

CONFIG = Path(__file__).resolve().parents[1] / "configs/knobs"
DEFAULT = json.loads((CONFIG / "experiment.json").read_text())
DEFAULT["precision"] = json.loads((CONFIG / "precision.json").read_text())
DEFAULT["source"] = json.loads((CONFIG.parent / "machine/source.json").read_text())
DEFAULT["timing"] = {"load_ms": 120}
FIELDS = {}


def field(group, path, label, unit, low, high, scope="camera", integer=False):
    default = DEFAULT
    for part in path.split("."):
        default = default[part]
    FIELDS[path] = dict(group=group, label=label, unit=unit, min=low, max=high,
                        scope=scope, default=default, integer=integer)


for laser in DEFAULT["lasers"]:
    scope = "camera" if laser in ("global_raman", "local_raman", "local_imaging") else "53S"
    prefix = f"lasers.{laser}."
    field(laser, prefix+"power_mw", "光源功率", "mW", .00001, 500, scope)
    field(laser, prefix+"transmission", "光路透过率", "", .001, 1, scope)
    field(laser, prefix+"waist_um", "输入束腰", "μm", .1, 10000, scope)

field("mot_each", "timing.load_ms", "装载时间", "ms", 50, 1500, "53S", True)
field("mot_each", "source.speed_y_m_s", "原子束速度", "m/s", 8, 25, "53S")
field("mot_each", "coil.current_a", "线圈电流", "A", .01, 10, "53S")
field("mot_each", "traps.capture_temperature_uk", "捕获温度", "μK", 1, 500, "53S")
field("moving_aod", "traps.after_cooling_uk", "冷却后温度", "μK", .1, 300, "53S")
field("local_raman", "control.raman_efficiency", "中继效率", "", .01, 1)
field("local_raman", "control.raman_pulse_ns", "脉冲宽度", "ns", 10, 1000)
field("camera", "camera.qe", "量子效率", "", .01, 1)
field("camera", "camera.read_noise_e", "读出噪声", "e⁻", 0, 100)
field("camera", "camera.background_photons_px_s", "背景光子", "px⁻¹ s⁻¹", 0, 100000)
field("camera", "camera.transmission", "成像透过率", "", .01, 1)
field("camera", "camera.defocus_um", "离焦量", "μm", -100, 100)
field("camera", "camera.magnification", "放大倍率", "×", 1, 30)
field("camera", "camera.detuning_mhz", "失谐", "MHz", -500, 500)
field("solver", "precision.shots", "每线路尝试", "次", 100, 100000, "53S", True)
field("solver", "precision.seed", "随机种子", "", 0, 2147483647, "53S", True)


def validate(p):
    values = p.get("values", {})
    if not isinstance(values, dict):
        raise ValueError("参数格式错误")
    for path, value in values.items():
        spec = FIELDS.get(path)
        if not spec or not p["camera"] or (spec["scope"] == "53S" and p["mode"] != "53S"):
            raise ValueError("参数不适用于当前场景")
        if (type(value) not in (int, float) or not spec["min"] <= value <= spec["max"]
                or spec["integer"] and type(value) is not int):
            raise ValueError("参数超出范围")


def apply(p, knobs, precision, source, timing):
    for path, value in p.get("values", {}).items():
        parts = path.split(".")
        target = dict(knobs, precision=precision, source=source, timing=timing)
        for part in parts[:-1]:
            target = target[part]
        target[parts[-1]] = value
