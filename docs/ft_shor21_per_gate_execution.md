# Per-gate fault-tolerant Shor-21 execution

## Scope

`neutral_atom.layers.l5_circuit.shor.fault_tolerant_shor21` executes the
compiled 13-qubit Beauregard circuit for `21 = 3 × 7`. The counting register has
10 qubits and the work register has 5 qubits. Every compiled `H`, `X`, `P`,
`Rz`, and `CZ` operation is sent through the same execution wrapper.

For each native gate the wrapper performs the following sequence.

1. Apply the exact logical gate to the 13-qubit statevector.
2. Sample a d=3 rotated surface-code memory cycle for each of the 13 logical
   patches using Stim.
3. Decode the X and Z sectors with PyMatching.
4. Apply the decoded logical Pauli frame to the statevector.
5. Record the gate, syndrome cycle, decoded residual, gate fault, and leakage.

The control qubit is measured and reset after each semi-classical QPE round.
The measured 10-bit value is passed to the existing continued-fraction factor
recovery routine.

## Local command

From the repository root, run:

```powershell
$env:PYTHONPATH = "$PWD/code"
python scripts/run_fault_tolerant_shor21.py `
  --out runs/ft_shor21_formal `
  --shots 8 `
  --seed 20261224 `
  --p-2q 0.001 `
  --p-1q 0.0002 `
  --idle-p 0.0002 `
  --p-ro 0.001
```

The report is written to `runs/ft_shor21_formal/report.json`.

## Resource accounting

The Beauregard algorithm uses 13 logical qubits. The d=3 patch model uses 17
physical qubits per patch, giving a bare minimum of 221 physical sites. This
does not include routing patches, spare loading sites, or magic-state
distillation. The current 100-atom target therefore does not host this full
encoded circuit.

## Status semantics

The report uses `model_status = MODEL_CONDITIONAL_FULL_ALGORITHM_QEC_LOOP` and
`validation = physical_validation_pending`. This means every algorithm gate
has passed through the local encoded execution and decoder loop. The logical
statevector is exact, while the physical syndrome cycles are a Stim/PyMatching
noise model. It is not an experimental claim about a built 221-atom device.

`full_physical_nonclifford_simulated` remains `false` because `P` and `Rz`
rotations are applied exactly at the logical statevector layer with a
parameterized residual gate-fault model. A laboratory-grade implementation
would additionally require verified logical non-Clifford injection,
distillation, routing, loss replacement, and hardware calibration.

