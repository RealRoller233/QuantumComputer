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
