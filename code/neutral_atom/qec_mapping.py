"""Conditional Pauli-twirl mapping from saved logical blocks to Stim."""
import numpy as np

from .rydberg import LOGICAL

I = np.eye(2,dtype=complex)
X = np.array([[0,1],[1,0]],dtype=complex)
Y = np.array([[0,-1j],[1j,0]],dtype=complex)
Z = np.diag([1,-1]).astype(complex)
PAULIS = dict(I=I,X=X,Y=Y,Z=Z)
LABELS = [a+b for a in "IXYZ" for b in "IXYZ"]
NONIDENTITY = LABELS[1:]
MATRICES = {label:np.kron(PAULIS[label[0]],PAULIS[label[1]]) for label in LABELS}
CZ = np.diag([1.,1.,1.,-1.])


def target_h(label):
    return label[0]+{"I":"I","X":"Z","Y":"Y","Z":"X"}[label[1]]


def twirl(blocks, weights=None):
    blocks = np.asarray(blocks,dtype=complex)
    if blocks.ndim == 2:
        blocks = blocks[None]
    if weights is None:
        weights = np.full(len(blocks),1/len(blocks))
    weights = np.asarray(weights,dtype=float)
    if weights.shape != (len(blocks),) or any(weights < 0) or not np.isclose(sum(weights),1):
        raise ValueError("twirl weights must be normalized non-negative branch weights")
    errors = blocks@CZ.conj().T
    probabilities = []
    for label in LABELS:
        pauli = MATRICES[label]
        amplitudes = np.einsum("ij,nji->n",pauli.conj(),errors)/4
        probabilities.append(float(np.sum(weights*abs(amplitudes)**2)))
    raw = np.asarray(probabilities)
    survival = float(np.sum(raw))
    measured_survival = float(np.sum(weights*np.array([np.sum(abs(block)**2)/4 for block in blocks])))
    if not np.isclose(survival,measured_survival,atol=1e-12,rtol=0):
        raise ValueError("Pauli twirl completeness failed")
    return raw,survival


def self_checks():
    p = .013
    blocks = [CZ]+[MATRICES[label]@CZ for label in NONIDENTITY]
    raw,_ = twirl(blocks,[1-p]+[p/15]*15)
    depolarizing_error = float(np.max(abs(raw-np.array([1-p]+[p/15]*15))))
    theta = .2
    rotation = np.cos(theta/2)*np.eye(4)-1j*np.sin(theta/2)*np.kron(X,I)
    raw,_ = twirl(rotation@CZ)
    expected = np.zeros(16)
    expected[LABELS.index("II")] = np.cos(theta/2)**2
    expected[LABELS.index("XI")] = np.sin(theta/2)**2
    rotation_error = float(np.max(abs(raw-expected)))
    raw,survival = twirl(np.sqrt(.93)*CZ)
    attenuation_error = max(abs(survival-.93),abs(raw[0]/survival-1))
    return dict(uniform_depolarizing_max_error=depolarizing_error,
                coherent_x_rotation_max_error=rotation_error,
                attenuation_conditional_identity_error=float(attenuation_error))


def build_mapping(event_ref, nominal, thermal, budget):
    if thermal is not None and len(thermal):
        channels = thermal
        source = "uniform average over retained thermal channels"
    else:
        channels = np.asarray(nominal)[None]
        source = "nominal channel only"
    blocks = channels[:,LOGICAL,:]
    raw,survival = twirl(blocks)
    if survival <= 0:
        raise ValueError("conditional Pauli mapping requires nonzero survival")
    conditional = raw/survival
    cx = np.array([conditional[LABELS.index(target_h(label))] for label in LABELS])
    pauli2 = cx[1:]
    if any(p < -1e-12 for p in pauli2) or sum(pauli2) > 1+1e-10:
        raise ValueError("invalid conditional Pauli probabilities")
    checks = self_checks()
    validated = all(value < 1e-12 for value in checks.values())
    unknown = [term["label"] for term in budget["terms"] if term["status"] == "unknown"]
    return dict(schema="neutral_atom/physical-to-stim-mapping-v1",event_ref=event_ref,
                status="conditional_pauli_twirl_validated" if validated else "mapping_validation_failed",
                validated=validated,conditional_on_no_leakage=True,source=source,
                method="p_P = mean_j |Tr(P^dagger A_j CZ^dagger)|^2 / 16; divide every p_P by survival",
                survival_probability=survival,leakage_probability_excluded=1-survival,
                cz_conditional_pauli_probabilities={label:float(value) for label,value in zip(LABELS,conditional)},
                cx_conditional_identity_probability=float(cx[0]),
                cx_pauli_labels=NONIDENTITY,cx_pauli_channel_2=[float(p) for p in pauli2],
                target_h_conjugation={label:target_h(label) for label in LABELS},
                assumptions=["ideal local H around each CZ/CX","homogeneous independent noise at every CX",
                             "Pauli twirl before Stim sampling","uniform average over retained thermal pairs",
                             "conditional on no leakage","round_time_s remains an assumed syndrome period",
                             "PyMatching detector model uses approximate_disjoint_errors=True"],
                excluded=["all leakage and its coherent amplitudes",*unknown,
                          "correlations between successive gates","non-Pauli coherent information"],
                analytic_checks=checks,full_channel_mapped=False,
                full_process_qec_status="pending_loss_aware_channel_and_unknown_dissipation",
                integration_review="B implementation using E's Stim/PyMatching foundation; E human sign-off not recorded")


def raman_single_qubit_error(optics_record=None, raman_npz=None):
    """Estimate mean 1Q Y-rotation error p_Y = <sin^2((theta - pi/2)/2)> on H targets."""
    if optics_record is None:
        return dict(probability=0.0, mean_abs_angle_error_rad=0.0, events_used=0,
                    source="not_provided", status="not_provided")
    events = [e for e in optics_record.get("events", []) if e.get("kind") == "h"]
    if not events:
        return dict(probability=0.0, mean_abs_angle_error_rad=0.0, events_used=0,
                    source="no_h_events", status="not_provided")
    target_deltas = []
    source = "nominal_optical_schedule"
    if raman_npz is not None:
        event_ids = list(raman_npz["event_ids"])
        atom_ids = list(raman_npz["atom_ids"])
        angles = np.asarray(raman_npz["angle_rad"], dtype=float)
        by_event = {str(eid): idx for idx, eid in enumerate(event_ids)}
        atom_slot = {str(aid): idx for idx, aid in enumerate(atom_ids)}
        for event in events:
            eid = event["event_id"]
            target = event["atom_ids"][0]
            if eid in by_event and target in atom_slot:
                target_deltas.append(angles[by_event[eid], :, atom_slot[target]] - np.pi / 2)
        if target_deltas:
            source = "thermal_raman_ensemble"
    if not target_deltas:
        for event in events:
            target = event["atom_ids"][0]
            site = event.get("sites", {}).get(target)
            if site and "angle_rad" in site:
                target_deltas.append(np.array([float(site["angle_rad"]) - np.pi / 2]))
    if not target_deltas:
        return dict(probability=0.0, mean_abs_angle_error_rad=0.0, events_used=0,
                    source="missing_site_angles", status="not_provided")
    deltas = np.concatenate(target_deltas)
    prob = float(np.mean(np.sin(deltas / 2.0) ** 2))
    return dict(
        probability=float(np.clip(prob, 0.0, 1.0)),
        mean_abs_angle_error_rad=float(np.mean(np.abs(deltas))),
        events_used=len(target_deltas),
        source=source,
        status="modelled_pauli_twirl_y_error",
    )


def camera_readout_flip_rate(camera_report=None):
    """Compute marginal per-qubit bit-flip rate from a 4x4 camera calibration matrix."""
    if camera_report is None or "calibration_counts" not in camera_report:
        return dict(probability=0.0, total_calibration_frames=0, conditional_on_retained=True,
                    source="not_provided", status="not_provided")
    counts = np.asarray(camera_report["calibration_counts"], dtype=float)
    if counts.shape != (4, 4) or np.any(counts < 0) or counts.sum() <= 0:
        raise ValueError("invalid 4x4 camera calibration_counts matrix")
    hamming = np.array([[bin(i ^ j).count("1") for j in range(4)] for i in range(4)], dtype=float)
    total = float(counts.sum())
    bit_flips = float(np.sum(counts * hamming))
    return dict(
        probability=float(np.clip(bit_flips / (2.0 * total), 0.0, 1.0)),
        total_calibration_frames=int(total),
        conditional_on_retained=True,
        source="camera_calibration_counts_marginal_bit_flip",
        status="modelled_conditional_on_retained",
    )


def build_extended_noise(mapping, *, optics=None, raman_npz=None, camera=None,
                         loss_mode="none", gate_scale=1.0,
                         single_qubit_scale=1.0, readout_scale=1.0):
    """Build an extended Stim noise prescription while keeping the baseline mapping untouched."""
    if loss_mode not in ("none", "depolarize_bound"):
        raise ValueError(f"unsupported loss_mode: {loss_mode}")
    if any(not np.isfinite(x) or x < 0 for x in (gate_scale, single_qubit_scale, readout_scale)):
        raise ValueError("noise scale factors must be finite and non-negative")

    base_pauli2 = np.asarray(mapping["cx_pauli_channel_2"], dtype=float)
    if base_pauli2.shape != (15,) or np.any(base_pauli2 < 0):
        raise ValueError("mapping cx_pauli_channel_2 must have 15 non-negative probabilities")
    scaled_pauli2 = base_pauli2 * gate_scale
    total_cond = float(scaled_pauli2.sum())
    if total_cond > 1.0 + 1e-12:
        raise ValueError("scaled conditional two-qubit Pauli error probability exceeds 1")
    if total_cond > 1.0:
        scaled_pauli2 = scaled_pauli2 / total_cond

    leak_base = float(mapping.get("leakage_probability_excluded", 0.0))
    leak_applied = float(np.clip(leak_base * gate_scale, 0.0, 1.0)) if loss_mode == "depolarize_bound" else 0.0
    # Conservatively replace leaked weight with a uniform 15-Pauli depolarizing mixture.
    cx_pauli2 = (1.0 - leak_applied) * scaled_pauli2 + (leak_applied / 15.0)
    if float(cx_pauli2.sum()) > 1.0 + 1e-12:
        raise ValueError("combined two-qubit Pauli channel exceeds 1")
    cx_pauli2 = np.clip(cx_pauli2, 0.0, 1.0)
    if float(cx_pauli2.sum()) > 1.0:
        cx_pauli2 = cx_pauli2 / float(cx_pauli2.sum())

    raman = raman_single_qubit_error(optics, raman_npz)
    readout = camera_readout_flip_rate(camera)
    single_q_y = float(np.clip(raman["probability"] * single_qubit_scale, 0.0, 1.0))
    readout_flip = float(np.clip(readout["probability"] * readout_scale, 0.0, 0.5))

    model_status = (
        "phenomenological_loss_bound" if loss_mode == "depolarize_bound" else "conditional_extended_pauli"
    )
    assumptions = [
        "baseline CZ noise comes from L4/mapping.json conditional Pauli twirl",
        "single-qubit H error is mapped to independent post-H Y_ERROR from Raman angle deviation",
        "readout error uses symmetric marginal bit-flip probability from retained camera calibration frames",
    ]
    if loss_mode == "depolarize_bound":
        assumptions.append(
            "per-gate excluded leakage is conservatively converted to a uniform two-qubit depolarizing replacement (no erasure flagging)"
        )
    limitations = [
        "does not model correlated leakage propagation across rounds or atom loss without replenishment",
        "excludes intermediate_state_scattering, rydberg_spontaneous_decay and laser_phase_and_intensity_noise",
        "physical validation pending; not a claim of full-machine fault-tolerant gain",
    ]
    return dict(
        schema="neutral_atom/extended-stim-noise-v1",
        validation="physical_validation_pending",
        event_ref=mapping["event_ref"],
        model_status=model_status,
        loss_mode=loss_mode,
        scales=dict(gate=float(gate_scale), single_qubit=float(single_qubit_scale), readout=float(readout_scale)),
        cx_pauli_channel_2=[float(p) for p in cx_pauli2],
        cx_total_error_probability=float(cx_pauli2.sum()),
        leakage_probability_applied=leak_applied,
        single_qubit_y_error=single_q_y,
        readout_flip_probability=readout_flip,
        components=dict(raman=raman, readout=readout),
        assumptions=assumptions,
        limitations=limitations,
    )
