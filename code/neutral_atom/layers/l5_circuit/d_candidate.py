"""D-side adapter for B's single-point 70S channel. Never infer V(R) from a single point."""
import math
import numpy as np

from ...io import read, write
from ...global_gate import gate_metrics


def snapshot_candidate(source, target):
    for name in ("fit.json", "gate_channel.json", "rydberg_gate.json"):
        write(target / name, read(source / name))


def bind_candidate(directory, upstream, reference):
    fit = read(directory / "fit.json")
    gate = read(directory / "rydberg_gate.json")
    channel = read(directory / "gate_channel.json")
    machine = upstream["machine"]
    atom = upstream["preparation"]["rydberg"]
    spacing = next(z["spacing_um"] for z in machine["zones"] if z["name"] == "gate")
    direct = next((r for r in atom["direct_blockade"] if r["R_um"] == spacing), None)
    if (direct is None or fit["schema"] != "neutral_atom/rydberg-70s-candidate-fit-v1"
            or not (machine["rydberg"]["state"] == atom["state"] == fit["states"]["rydberg"]
                    == gate["states"]["rydberg"] == "70S1/2")):
        raise ValueError("A/B state or direct ARC point mismatch")
    pulse = fit["pulse"]
    omega = 2 * np.pi * fit["omega_rabi_Hz"]
    interaction = direct["detuning_GHz"] * 2 * np.pi * 1e9
    checks = [(spacing * 1e-6, fit["distance_m"]), (gate["distance_m"], fit["distance_m"]),
              (atom["omega_rabi_Hz"], fit["omega_rabi_Hz"]),
              (machine["rydberg"]["omega_rabi_Hz"], fit["omega_rabi_Hz"]),
              (direct["detuning_GHz"], fit["interaction"]["detuning_GHz"]),
              (direct["v_over_omega"], fit["interaction"]["v_over_omega"]),
              (interaction / omega, direct["v_over_omega"]), (gate["interaction_rad_s"], interaction),
              (2 * pulse["duration_s"], pulse["total_duration_s"]),
              (pulse["area_rad"], pulse["duration_s"] * omega)]
    if not all(math.isclose(x, y, rel_tol=1e-10, abs_tol=0) for x, y in checks):
        raise ValueError("A/B candidate parameter mismatch")
    if (gate["pulse_durations_s"] != [pulse["duration_s"]] * 2
            or any(gate["addressing"][k] != v for k, v in pulse.items())
            or not np.allclose(gate["rabi_rad_s"], [omega, omega], rtol=1e-10, atol=0)
            or channel["event_ref"] != gate["event_ref"]
            or channel["input_basis"] != ["00", "01", "10", "11"]
            or channel["output_basis"] != ["00","01","0r","10","11","1r","r0","r1","rr"]
            or channel["logical_output_indices"] != [0, 1, 3, 4]):
        raise ValueError("B pulse, event or basis mismatch")
    nominal = channel["nominal"]
    operator = np.array(nominal["kraus_real"]) + 1j*np.array(nominal["kraus_imag"])
    logical = np.array(gate["logical_block_real"]) + 1j*np.array(gate["logical_block_imag"])
    if (operator.shape != (9, 4) or not np.allclose(operator.conj().T @ operator, np.eye(4), atol=1e-10, rtol=0)
            or not np.allclose(operator[[0, 1, 3, 4]], logical, atol=1e-10, rtol=0)
            or not math.isclose(gate_metrics(logical)["mean_logical_survival"],
                                gate["metrics"]["mean_logical_survival"], abs_tol=1e-10)):
        raise ValueError("invalid B 70S channel")

    duration = pulse["total_duration_s"]
    reference["candidate"] = dict(fit=fit, gate=gate, operator=operator)
    reference["machine"]["gate_time_s"] = duration
    reference["gate"].update(duration_s=duration, event_ref=gate["event_ref"], distance_m=fit["distance_m"],
                             source=gate["source"], method=gate["model"])
    cz = next(e for e in reference["control"] if e["kind"] == "cz")
    cz.update(event_id=gate["event_ref"], source=gate["source"], duration_s=duration)
    # Reference optics are retained for coordinates only. No 53S blockade radius is used.
    reference["rydberg"] = dict(states=fit["states"], source=gate["source"], global_pulse=pulse)
