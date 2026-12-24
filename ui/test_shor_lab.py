"""AtomLab Shor backend service and HTTP API end-to-end tests."""
import json
import tempfile
import threading
import time
import unittest
import urllib.error
import urllib.request
from pathlib import Path
from unittest.mock import patch

from ui import lab, shor_service


def _post_json(url, payload, host):
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={
            "Content-Type": "application/json",
            "Origin": f"http://{host}",
            "Host": host,
        },
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=15) as resp:
        return resp.status, json.loads(resp.read().decode("utf-8"))


class ShorLabTest(unittest.TestCase):
    def test_build_encoded_6logical_102_atom_replay(self):
        # 102-atom 6-logical RB5000 apparatus real replay check
        from neutral_atom.layers.l5_circuit.shor.apparatus_bridge import run_rb5000_encoded_shor21

        rb_enc = run_rb5000_encoded_shor21(n_apparatus_trials=1, shots_per_trial=20, seed=20261224)
        rep102 = shor_service.build_encoded_6logical_replay(rb_enc, is_preview=False)
        self.assertTrue(rep102["encoded_6logical_layout"])
        self.assertEqual(rep102["rendered_atoms"], 102)
        self.assertEqual(len(rep102["sites"]), 102)
        self.assertEqual(len(rep102["patch_boxes"]), 6)
        self.assertEqual(len(rep102["events"]), 37)  # load + move + init + 11*3 rounds + postprocess
        self.assertTrue(any(e.get("fired_ancillas") for e in rep102["events"] if e["kind"] == "syndrome"))
        self.assertTrue(any(e.get("measured_map") for e in rep102["events"] if e["kind"] == "readout"))

    def test_estimate_payload_covers_standard_semiclassical_and_analytic(self):
        e21 = shor_service.estimate_payload(dict(modulus=21, base=2, counting_qubits=11, qft_architecture="standard_qpe"))
        self.assertTrue(e21["valid"])
        self.assertTrue(e21["can_run_simulation"])
        self.assertEqual(e21["algorithm_circuit_qubits"], 16)
        self.assertEqual(e21["compiler_resource_qubits"], 13)
        self.assertEqual(e21["actually_simulated_statevector_qubits"], 16)
        self.assertEqual(e21["order_diagnostic"], 6)
        self.assertEqual(e21["iqft_native_cz"], 125)

        e143_std = shor_service.estimate_payload(dict(modulus=143, base=2, counting_qubits=16, qft_architecture="standard_qpe"))
        self.assertFalse(e143_std["can_run_simulation"])
        self.assertTrue(e143_std["semiclassical_feasible"])

        e143_sc = shor_service.estimate_payload(dict(modulus=143, base=2, counting_qubits=16, qft_architecture="semiclassical_qft"))
        self.assertTrue(e143_sc["can_run_simulation"])
        self.assertEqual(e143_sc["actually_simulated_statevector_qubits"], 9)

        e_big = shor_service.estimate_payload(dict(modulus=10403, base=2, counting_qubits=28, qft_architecture="semiclassical_qft"))
        self.assertTrue(e_big["valid"])
        self.assertFalse(e_big["can_run_simulation"])
        self.assertEqual(e_big["compiler_resource_qubits"], 31)

        self.assertFalse(shor_service.estimate_payload(dict(modulus=23, base=2))["valid"])
        self.assertFalse(shor_service.estimate_payload(dict(modulus=21, base=3))["valid"])

    def test_check_shor_validation_rejects_bad_inputs(self):
        bad_payloads = [
            dict(modulus=23, base=2),
            dict(modulus=20, base=3),
            dict(modulus=21, base=3),
            dict(modulus=143, base=2, counting_qubits=16, qft_architecture="standard_qpe"),
            dict(modulus=21, base=2, shots=True),
            dict(modulus=21, base=2, shots=10),
            dict(modulus=21, base=2, unknown_key=1),
            dict(modulus=21, base=2, noise_scope="qft_only", physics_source="ref:nonexistent"),
            dict(modulus=21, base=2, noise_scope="qft_only", physics_source="ref:ce", loading_mode="bernoulli_from_l2"),
        ]
        for bad in bad_payloads:
            with self.assertRaises(ValueError):
                shor_service.check_shor(bad)

    def test_build_and_preview_shor_replay_standard_semiclassical_and_honest_failure(self):
        # 1. Standard QPE preview for N=21 (5+11 = 16 schematic atoms, 11 modmul + 11 iqft)
        p21 = shor_service.preview_shor_replay(dict(modulus=21, base=2, counting_qubits=11, qft_architecture="standard_qpe"))
        self.assertTrue(p21["shor_layout"])
        self.assertTrue(p21["is_preview"])
        self.assertFalse(p21["shor_is_error_corrected"])
        self.assertEqual(p21["rendered_atoms"], 16)
        self.assertEqual(len(p21["sites"]), 16)
        self.assertIn("53S", p21["schematic_disclaimer"])
        modmul_evs = [e for e in p21["events"] if e["kind"] == "modmul"]
        iqft_evs = [e for e in p21["events"] if e["kind"] == "iqft"]
        self.assertEqual(len(modmul_evs), 11)
        self.assertEqual(len(iqft_evs), 11)
        self.assertEqual([e["stage_meta"]["multiplier_mod_N"] for e in modmul_evs], [16, 4, 16, 4, 16, 4, 16, 4, 16, 4, 2])
        self.assertEqual(p21["total_compiled_cz"], 28351)
        site_ids = {s["atom_id"] for s in p21["sites"]}
        for ev in p21["events"]:
            self.assertTrue(set(ev["atom_ids"]).issubset(site_ids))
            for a_id, b_id in ev["links"]:
                self.assertIn(a_id, site_ids)
                self.assertIn(b_id, site_ids)

        # 2. Semi-classical QFT preview for N=143 (1 reused control + 8 work = 9 atoms, 16 rounds, 0 separate iqft)
        p143 = shor_service.preview_shor_replay(dict(modulus=143, base=2, counting_qubits=16, qft_architecture="semiclassical_qft"))
        self.assertEqual(p143["rendered_atoms"], 9)
        self.assertEqual(sum(1 for s in p143["sites"] if s["role"] == "reuse_ctrl"), 1)
        self.assertEqual(sum(1 for s in p143["sites"] if s["role"] == "work"), 8)
        self.assertEqual(sum(1 for e in p143["events"] if e["kind"] == "modmul"), 16)
        self.assertEqual(sum(1 for e in p143["events"] if e["kind"] == "iqft"), 0)

        # 3. Honest failure replay when zero shots recovered (never fabricate a recovered shot)
        fail_rep = shor_service.build_shor_replay(
            dict(modulus=21, base=2, work_qubits=5, counting_qubits=11, qft_architecture="standard_qpe"),
            {},
            [dict(attempt="0", terminal_status="gate_leakage", measured_bits="", measured_y="", convergent_r="", extended_factors="")],
            is_preview=False,
        )
        self.assertFalse(fail_rep["representative_shot"]["recovered"])
        self.assertFalse(fail_rep["representative_shot"]["readable"])
        ro_ev = next(e for e in fail_rep["events"] if e["kind"] == "readout")
        self.assertTrue(all(v == -1 for v in ro_ev["measured_map"].values()))
        self.assertIn("gate_leakage", ro_ev["title"])

        # 4. Beauregard 13q gate-by-gate preview renders 13 register atoms (c* + 5w + 6b + anc)
        p21_bg = shor_service.preview_shor_replay(
            dict(modulus=21, base=2, counting_qubits=11, qft_architecture="beauregard_gate_by_gate")
        )
        self.assertEqual(p21_bg["rendered_atoms"], 13)
        self.assertEqual(len(p21_bg["sites"]), 13)
        self.assertIn("anc", {s["atom_id"] for s in p21_bg["sites"]})

        # 5. Estimate and check_shor accept P1-P2 options
        e_bg = shor_service.estimate_payload(
            dict(modulus=21, base=2, counting_qubits=11, qft_architecture="beauregard_gate_by_gate")
        )
        self.assertTrue(e_bg["can_run_simulation"])
        self.assertEqual(e_bg["actually_simulated_statevector_qubits"], 13)
        clean_native = shor_service.check_shor(
            dict(
                modulus=21,
                base=2,
                counting_qubits=11,
                qft_architecture="standard_qpe",
                noise_scope="qft_only",
                physics_source="ref:ce",
                shots=100,
                rearrangement_mode="native_shor_planner",
            )
        )
        self.assertEqual(clean_native["rearrangement_mode"], "native_shor_planner")
        clean_rb = shor_service.check_shor(
            dict(
                modulus=21,
                base=2,
                counting_qubits=11,
                qft_architecture="standard_qpe",
                noise_scope="qft_only",
                physics_source="ref:ce",
                shots=100,
                rearrangement_mode="rb5000_extrapolation",
            )
        )
        self.assertEqual(clean_rb["rearrangement_mode"], "rb5000_extrapolation")
        # Apparatus-coupled 6-logical (102-atom) RB5000 preset validation
        clean_rb_enc = shor_service.check_shor(
            dict(
                modulus=21,
                base=2,
                counting_qubits=11,
                qft_architecture="semiclassical_qft",
                noise_scope="ideal",
                physics_source="apparatus:rb5000",
                shots=60,
                include_encoded_6logical=True,
            )
        )
        self.assertTrue(clean_rb_enc["include_encoded_6logical"])
        with self.assertRaises(ValueError):
            shor_service.check_shor(
                dict(
                    modulus=21,
                    base=2,
                    counting_qubits=11,
                    qft_architecture="semiclassical_qft",
                    noise_scope="qft_only",
                    physics_source="apparatus:rb5000",
                    shots=60,
                    include_encoded_6logical=True,
                )
            )

    def test_http_shor_estimate_run_result_and_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp) / "runs"
            runs.mkdir()
            fresh_job = {"state": "idle"}
            with patch.object(lab, "RUNS", runs), patch.object(lab, "job", fresh_job):
                server = lab.ThreadingHTTPServer(("127.0.0.1", 0), lab.Handler)
                port = server.server_port
                host = f"127.0.0.1:{port}"
                base_url = f"http://{host}"
                thread = threading.Thread(target=server.serve_forever, daemon=True)
                thread.start()
                try:
                    # 1. Static JS and /status
                    with urllib.request.urlopen(f"{base_url}/shor_panel.js") as resp:
                        self.assertEqual(resp.status, 200)
                        self.assertIn("text/javascript", resp.headers["Content-Type"])
                    with urllib.request.urlopen(f"{base_url}/status") as resp:
                        st = json.loads(resp.read().decode("utf-8"))
                        self.assertEqual(st["version"], "studio-2")
                        self.assertIn("rsa5_21_5plus11", st["shorPresets"])
                        self.assertIn("rsa5_21_upgraded_100atom", st["shorPresets"])
                        self.assertIn("rsa5_21_rb5000_encoded_6logical", st["shorPresets"])
                        self.assertTrue(any(s["id"] == "ref:ce" for s in st["shorPhysicsSources"]))
                        self.assertTrue(any(s["id"] == "apparatus:rb5000" for s in st["shorPhysicsSources"]))
                        self.assertTrue(any(s["id"] == "target:course_100atom" for s in st["shorPhysicsSources"]))

                    # 2. POST /shor/estimate and /shor/preview
                    code, est = _post_json(f"{base_url}/shor/estimate", dict(modulus=21, base=2, counting_qubits=11), host)
                    self.assertEqual(code, 200)
                    self.assertEqual(est["algorithm_circuit_qubits"], 16)
                    code, prev = _post_json(f"{base_url}/shor/preview", dict(modulus=21, base=2, counting_qubits=11), host)
                    self.assertEqual(code, 200)
                    self.assertTrue(prev["shor_layout"])
                    self.assertEqual(prev["rendered_atoms"], 16)
                    code, prev102 = _post_json(
                        f"{base_url}/shor/preview",
                        dict(modulus=21, base=2, counting_qubits=11, qft_architecture="semiclassical_qft", include_encoded_6logical=True),
                        host,
                    )
                    self.assertEqual(code, 200)
                    self.assertTrue(prev102["encoded_6logical_layout"])
                    self.assertEqual(prev102["rendered_atoms"], 102)
                    self.assertEqual(len(prev102["patch_boxes"]), 6)
                    self.assertTrue(any(e["kind"] == "syndrome" for e in prev102["events"]))

                    # 3. Invalid POST /shor/run returns 400
                    with self.assertRaises(urllib.error.HTTPError) as ctx:
                        _post_json(f"{base_url}/shor/run", dict(modulus=23, base=2), host)
                    self.assertEqual(ctx.exception.code, 400)

                    # 4. Run real Shor-21 (5+11) + independent 5-patch d=3 memory via HTTP
                    code, submitted = _post_json(
                        f"{base_url}/shor/run",
                        dict(
                            modulus=21,
                            base=2,
                            counting_qubits=11,
                            qft_architecture="standard_qpe",
                            noise_scope="ideal",
                            physics_source="ref:ce",
                            shots=120,
                            seed=42,
                            include_five_logical=True,
                            qec_shots=200,
                        ),
                        host,
                    )
                    self.assertEqual(code, 200)
                    run_key = submitted["key"]
                    self.assertTrue(run_key.startswith("shor-"))

                    deadline = time.monotonic() + 60
                    final_status = None
                    while time.monotonic() < deadline:
                        with urllib.request.urlopen(f"{base_url}/status") as resp:
                            final_status = json.loads(resp.read().decode("utf-8"))
                        if final_status["job"]["state"] != "running":
                            break
                        time.sleep(0.25)
                    self.assertEqual(final_status["job"]["state"], "done", msg=final_status["job"])
                    self.assertIn(run_key, final_status["shorRuns"])

                    # 5. Fetch result, report, CSV
                    with urllib.request.urlopen(f"{base_url}/shor/result/{run_key}") as resp:
                        res = json.loads(resp.read().decode("utf-8"))
                        self.assertEqual(res["shor"]["modulus"], 21)
                        self.assertEqual(res["shor"]["counting_qubits"], 11)
                        self.assertEqual(sum(res["shor"]["terminal_counts"].values()), 120)
                        self.assertIsNotNone(res["five_logical_memory"])
                        self.assertFalse(res["five_logical_memory"]["shor_is_error_corrected"])
                        self.assertIsNotNone(res["five_logical_memory"]["ft_bridge"])
                        self.assertFalse(res["five_logical_memory"]["ft_bridge"]["shor_is_error_corrected"])
                        self.assertIsNotNone(res["five_logical_memory"]["candidate_comparison"])
                        self.assertIsNotNone(res["five_logical_memory"]["qec_acceptance"])
                        self.assertEqual(res["five_logical_memory"]["qec_acceptance"]["verdict"], "NO_QEC_GAIN")
                        self.assertIsNotNone(res["five_logical_memory"]["transversal_clifford"])
                        self.assertEqual(
                            res["five_logical_memory"]["transversal_clifford"]["current"]["bases"]["z"]["effective_distance_verified"],
                            3,
                        )
                        self.assertIsNotNone(res["five_logical_memory"]["logical_shor_extrapolation"])
                        self.assertFalse(res["five_logical_memory"]["logical_shor_extrapolation"]["shor_is_error_corrected"])
                        self.assertTrue(res["replay"]["shor_layout"])
                        self.assertFalse(res["replay"]["is_preview"])
                        self.assertEqual(res["replay"]["rendered_atoms"], 16)
                        self.assertTrue(res["replay"]["representative_shot"]["recovered"])
                    with urllib.request.urlopen(f"{base_url}/shor/report/{run_key}") as resp:
                        rep = json.loads(resp.read().decode("utf-8"))
                        self.assertEqual(rep["status"], "completed")
                    with urllib.request.urlopen(f"{base_url}/shor/csv/{run_key}") as resp:
                        csv_text = resp.read().decode("utf-8")
                        self.assertIn("terminal_status", csv_text)

                    # 6. Run a compact 1D sensitivity scan on N=15 via HTTP
                    code, scan_sub = _post_json(
                        f"{base_url}/shor/run",
                        dict(
                            modulus=15,
                            base=7,
                            counting_qubits=8,
                            qft_architecture="standard_qpe",
                            noise_scope="qft_only",
                            physics_source="ref:ce_cold",
                            shots=80,
                            seed=7,
                            scan=dict(axis="cz_total_error", points=[0.0, 0.01]),
                        ),
                        host,
                    )
                    self.assertEqual(code, 200)
                    scan_key = scan_sub["key"]
                    deadline = time.monotonic() + 60
                    while time.monotonic() < deadline:
                        with urllib.request.urlopen(f"{base_url}/status") as resp:
                            final_status = json.loads(resp.read().decode("utf-8"))
                        if final_status["job"]["state"] != "running":
                            break
                        time.sleep(0.25)
                    self.assertEqual(final_status["job"]["state"], "done", msg=final_status["job"])
                    with urllib.request.urlopen(f"{base_url}/shor/result/{scan_key}") as resp:
                        scan_res = json.loads(resp.read().decode("utf-8"))
                        self.assertEqual(len(scan_res["scan"]["rows"]), 2)
                finally:
                    server.shutdown()
                    server.server_close()


if __name__ == "__main__":
    unittest.main()
