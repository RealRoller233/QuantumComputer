"""Two simultaneous global pulses in the effective two-atom blockade model."""
import numpy as np


def propagate(omega, interaction, detuning, duration, phase_jump):
    """Return the computational block before local phase correction."""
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
    logical = [0,1,3,4]
    return total[np.ix_(logical,logical)]


def gate_metrics(block):
    target = np.array([1.,1.,1.,-1.])
    survival = float(np.sum(abs(block)**2)/4)
    overlap = float(abs(target @ np.diag(block))**2 / 16)
    return dict(mean_logical_survival=survival, cz_process_overlap_including_leakage=overlap)
