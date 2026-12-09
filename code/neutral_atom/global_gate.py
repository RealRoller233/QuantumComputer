"""Two simultaneous global pulses in the effective two-atom blockade model."""
import numpy as np


def propagate_full(omega, interaction, detuning, duration, phase_jump):
    """Return the full nine-state propagator before local phase correction."""
    lowering = np.zeros((3,3),dtype=complex)
    lowering[1,2] = 1.
    r = np.diag([0.,0.,1.])
    eye = np.eye(3)
    static = interaction*np.kron(r,r)-detuning[0]*np.kron(r,eye)-detuning[1]*np.kron(eye,r)
    total = np.eye(9,dtype=complex)
    for phase in (0.,phase_jump):
        transition = np.exp(-1j*phase)*lowering
        x = transition+transition.conj().T
        hamiltonian = static + .5*(omega[0]*np.kron(x,eye)+omega[1]*np.kron(eye,x))
        e,v = np.linalg.eigh(hamiltonian)
        total = ((v*np.exp(-1j*e*duration)) @ v.conj().T) @ total
    return total


def propagate(omega, interaction, detuning, duration, phase_jump):
    """Return the computational block before local phase correction."""
    total = propagate_full(omega,interaction,detuning,duration,phase_jump)
    logical = [0,1,3,4]
    return total[np.ix_(logical,logical)]


def gate_metrics(block):
    target = np.diag([1.,1.,1.,-1.])
    relative = target.conj().T@block
    trace = np.trace(relative)
    norm = float(np.sum(abs(block)**2))
    survival = norm/4
    overlap = float(abs(trace)**2/16)
    average_fidelity = float((abs(trace)**2+norm)/20)
    u,_,vh = np.linalg.svd(block)
    closest_unitary = u@vh
    coherent_fidelity = float(abs(np.trace(target.conj().T@closest_unitary))**2/16)
    return dict(mean_logical_survival=survival,
                mean_leakage_probability=1-survival,
                cz_process_overlap_including_leakage=overlap,
                cz_average_state_fidelity_including_leakage=average_fidelity,
                cz_average_state_infidelity_including_leakage=1-average_fidelity,
                closest_unitary_cz_process_fidelity=coherent_fidelity,
                coherent_phase_rotation_infidelity=1-coherent_fidelity)
