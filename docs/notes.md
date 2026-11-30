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

### Runs (2026-11-29)
- The first `pes.py` run used 4 HEA restarts on every system. LiH-6q took about 6 min per point
  (48 HEA parameters, about 50k evaluations per L-BFGS-B run), which projected to more than 2 h.
  I killed it after H2 finished, cut LiH-6q to 2 restarts, and reran only LiH
  (`pes.py LiH-6q LiH-10q`, 66 min). H2 kept its 4 restarts. The partial LiH-6q lines in
  `results/pes.log` come from the killed run; `results/pes_lih.log` is the run whose numbers are used.
- **HEA local minima.** On LiH-6q, the best of 2 restarts reached chemical accuracy at only 7 of
  21 bond lengths. That made the HEA equilibrium fit (1.64 Å) unreliable, so it is left out of
  the README. Phase 2 idea: warm-start each bond length from the previous point's parameters.
- **COBYLA vs L-BFGS-B evaluation counts.** For UCCSD, COBYLA used fewer *evaluations* than
  L-BFGS-B (97 vs 250 for H2) because each parameter-shift gradient costs 2 × (# Pauli rotations)
  evaluations: 24 for H2-UCCSD, since one double excitation alone is 8 rotations. Per
  *iteration*, L-BFGS-B is far ahead (8 vs 71). This is the usual tradeoff on hardware.
- **Re-optimizing under depolarizing noise barely helps.** The noisy optimum has almost the same
  parameters as the noiseless one (its exact energy is within 0.02 mHa for p2 ≤ 3e-3).
  Depolarizing noise mostly shrinks the state toward the maximally mixed state rather than
  moving the minimum, so mitigation (ZNE) is the lever, not re-optimization.
- **CNOT counts are naive.** H2-UCCSD is 56 CNOTs: 8 strings × 6 for the double excitation,
  plus 4 × 2 for the singles. Gate-efficient fermionic-excitation circuits are a phase-2 ablation.

## Phase 2 (2026-11-29 / 30)

### Bug: duplicated bond length in the LiH grids
`np.arange(0.9, 2.2, 0.1)` returns 2.2000000000000006 as its last element, which rounds to 2.2,
and the second segment also starts at 2.2. So both phase-1 LiH curves contained 2.2 Å twice
(21 rows, 20 unique). The duplicate runs are identical (same seed) and do not affect the curves
or the equilibrium fits. But they did inflate counts: the phase-1 README said HEA reached
chemical accuracy at "7/21" LiH-6q points; the correct count is **7/20**. Fixed by wrapping the
grids in `np.unique` and by deduplicating in all analysis code (`common.dedupe`), so the
already-computed results did not need a rerun.

### Bug: two processes writing one JSON file
`ansatz_ablation.py warm` and `ansatz_ablation.py h4 depth` ran in parallel and would each have
overwritten `ansatz_ablation.json` with only its own parts. Caught before either finished: the
warm run was restarted, now writing to `ansatz_warm.json`. Each part also re-reads the file
right before writing.

### Typst
`angle.l` / `angle.r` are deprecated in the installed Typst version (they error as "unknown
symbol modifier"); use `chevron.l` / `chevron.r`.

### Findings worth remembering
- Peephole cancellation removes about half the 1q gates but only 5-10% of CNOTs. Consecutive
  Pauli strings rarely have identical ladders. Real savings need excitation-specific circuits.
- Shot cost by mapping is not monotone: parity/BK are cheaper than JW on H2 (2 vs 5 groups),
  but JW is cheapest on LiH-6q and BK the most expensive (38 groups).
- ZNE variance amplification measured at 1.65× (linear) and 2.59-2.81× (Richardson), above the
  equal-variance theory values (1.58×, 2.28×), most likely because folded circuits are more mixed.
- The H4 + depth process was stopped once H4 was saved, and the depth ablation ran in a
  separate process (`ansatz_depth.json`, `ansatz_depth.log`) to use both allowed threads. The
  few `depth` lines at the end of `results/ansatz_ablation.log` come from the stopped process
  and are not used.
- **Warm start** (LiH-6q HEA): smooth error curve, 9/20 within 1.6 mHa (cold: 7/20), median
  1.61 vs 3.64 mHa. It stays in one basin, which peaks at 9.2 mHa at 2.8 Å. A modest
  improvement, not a fix.
- **HEA depth** on LiH-6q: at L=1 every start ends at the same ~19 mHa (an expressibility
  limit); L=3 gives 2/5 starts within chemical accuracy and L=4 gives 4/5. Over-parameterization
  helps the optimizer.
- **H4**: UCCSD gets 7/11 geometries within 1.6 mHa (worst 3.54 mHa, from 1.6 Å onward), and
  the two orderings differ by up to 1.02 mHa.

### Report toolchain
- `report/make_numbers.py` writes `report/numbers.typ`, so every number in the report and the
  one-pager is a variable computed from `results/*.json`. `report/compile.py` compiles both
  with the shared `_tools` Typst and prints full diagnostics. (The plain `TypstError` message
  omits the source location.)
- Template feedback for `_templates/report.typ` (not changed, as required): `result-table` has
  no font-size option, so wide tables wrap at 11 pt. I wrapped each one locally in
  `set text(9pt)`. A `size:` argument on `result-table` would make this uniform across repos.
