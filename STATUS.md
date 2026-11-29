# STATUS: qchem-vqe (end of phase 1, 2026-11-29)

## What works
- `src/qvqe/`: Pauli algebra; fermion operators and molecular Hamiltonians; JW / parity / BK as
  binary encodings; parity tapering; sector-restricted exact diagonalization; a statevector
  simulator built on Pauli rotations; HEA and UCCSD ansätze; parameter-shift gradients;
  COBYLA / L-BFGS-B / SPSA; QWC-grouped shot sampling; native compilation; a density-matrix
  simulator with depolarizing noise; ZNE.
- 28 pytest tests pass (`python -m pytest`, ~20 s). They include cross-checks against
  OpenFermion and PySCF.

## Headline results (all simulated; tables in `results/summary.md`)
- UCCSD-VQE matches the exact active-space energy along the whole curve. Max error:
  H2 2.7e-15 Ha, LiH-6q 5.8e-10 Ha, LiH-10q 3.3e-10 Ha (`results/pes.json`). This is expected
  with 2 active electrons.
- HEA-VQE reaches chemical accuracy at 24/25 H2 points and 7/21 LiH-6q points (`results/pes.json`).
- The LiH active space costs up to 2.61 mHa against full FCI at 6 qubits and 0.59 mHa at 10 qubits.
- Equilibrium R (FCI / UCCSD / HF): H2 0.735 / 0.735 / 0.712 Å; LiH-10q 1.546 / 1.546 / 1.510 Å.
- Depolarizing noise: H2-UCCSD (56 CNOTs) has a 4.6 mHa error at p2 = 1e-4. Richardson ZNE gets
  it back to chemical accuracy up to p2 = 1e-3 (exact expectation values) (`results/noise.json`).
- Shots needed for a 1.6 mHa standard deviation: about 1.5e5 for H2 and about 3e5 for LiH-6q.
- Optimizers: `results/optimizers.json`; figure `results/figures/optimizer_convergence.png`.

## Left for phase 2
- Ablations: mapping (JW vs BK vs tapered parity: Pauli weight, CNOT count, noise sensitivity),
  HEA depth, UCCSD excitation ordering, warm-started PES scans, more seeds with confidence intervals.
- A gate-efficient excitation compilation (fewer CNOTs), then a rerun of the noise study.
- ZNE combined with shot noise (variance amplification); readout error.
- Possibly a molecule with more than 2 active electrons (e.g. LiH (4e, 4o) or BeH2), where UCCSD
  is no longer exact.
- Technical report (`report/`) and one-pager (`onepager/`).

## Repo
https://github.com/SarthakNarang123/qchem-vqe
