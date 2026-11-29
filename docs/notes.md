# Lab notebook: qchem-vqe

## 2026-11-29: phase 1

### Environment
- PySCF 2.15.1 and OpenFermion 1.8.1 both pip-install and run on Windows 11 / Python 3.12
  (I expected PySCF to need WSL; it did not). Installed into a project `.venv` created with
  `--system-site-packages` so the global numpy/scipy/matplotlib get reused.
- OpenFermion is used **only in tests**, as an independent check of our own mappings.

### Design decisions
- **Pauli strings as `(x, z)` bit masks.** The key always means the Hermitian label (with Y),
  and the code converts to the bare product `X^x Z^z` with the phase `i^{#Y}` wherever it needs
  to. Products, commutation checks and applying a string to a state are then integer operations.
  Qubit 0 = least-significant bit of the basis index.
- **All mappings are one function.** JW, parity and Bravyi-Kitaev are all binary linear
  encodings `q = A n (mod 2)`. Write the Majoranas in JW form, then send `X^a Z^b → X^{Aa} Z^{A^{-T}b}`.
  JW is `A = I`, parity is the lower-triangular all-ones matrix, and BK is the Fenwick-tree matrix.
  This replaced the plan of hand-coding the update/parity/remainder sets from Seeley, Richard
  and Love. It is shorter and works for any n. Our BK output matches OpenFermion's
  `bravyi_kitaev_tree` term for term, and our JW matches `jordan_wigner`.
- **Block spin ordering** (all alpha orbitals first, then all beta). With this ordering, parity
  qubits m-1 and 2m-1 hold the alpha parity and the total parity, so the two-qubit tapering is
  just "replace Z by its eigenvalue on those qubits". H2 goes from 4 to 2 qubits with the same
  ground energy.
- **Exact diagonalization is restricted to the (N_alpha, N_beta) sector.** The qubit Hamiltonian
  covers the whole Fock space, and the global minimum need not be the neutral molecule. In any
  binary encoding the number operators contain only Z's, so the sector is a set of basis indices.
- **Every parameterized gate is a Pauli rotation** `exp(-i φ/2 P)`. This makes the
  parameter-shift rule one formula: `dE/dθ_k = Σ_g c_g [E(φ_g+π/2) − E(φ_g−π/2)]/2`. Each UCCSD
  excitation encodes to commuting Pauli strings, so its exponential is an exact product of
  rotations (checked against `scipy.linalg.expm` in the tests). Across excitations it is a
  first-order Trotter product ("disentangled UCCSD"): doubles first, then singles.
- **Gradient cost is counted the hardware way**: 2 energy evaluations per parameterized gate.
  The simulator caches prefix states to save wall time, but that does not change the count.
- **Noise model.** Pauli rotations are compiled to {basis change, CNOT ladder, RZ}, and the
  compiled circuit is checked against the statevector result. The density-matrix simulation
  applies 1q depolarizing (p1) after each 1q gate and 2q depolarizing (p2) after each CNOT, with
  p1 = p2/10. ZNE uses global folding `U(U†U)^k`, which really triples or quintuples the noisy
  gates rather than just rescaling p.

### Bugs / surprises
- The first HEA test assumed θ = 0 gives the HF energy. It does not: the CNOT ladder permutes
  the HF bitstring (|0101⟩ → another basis state), which gave −0.52 Ha instead of −1.117 Ha.
  Fixed the docstring and test, not the ansatz; this is a real property of the HEA.
- LiH "sigma" active space = MOs 1, 2, 5 (MOs 3 and 4 are the degenerate Li 2p π pair).
  This choice is made by index from the RHF orbital ordering, which held over our bond-length grid.

### Caveat on the UCCSD results
Every system here has **2 active electrons**. With 2 electrons, singles plus doubles from HF
reach every determinant in the sector, so UCCSD reaching the exact active-space energy is
expected, not impressive. The hardware-efficient ansatz is the informative comparison, and so
is the frozen-core/active-space error relative to full FCI.
