#import "../../_templates/report.typ": *
#import "numbers.typ": *

= System design and implementation <sec:impl>

== Architecture

The package `qvqe` (in `src/qvqe/`) is about 1,500 lines of typed, documented Python (including docstrings) on top of
NumPy and SciPy. PySCF is called in exactly one module. @fig:arch shows the data flow. Every
arrow is a pure function of its inputs, so each stage can be tested on its own.

#figure(
  {
    set text(8.5pt)
    let b(t, f: shade) = rect(fill: f, stroke: 0.6pt + accent, radius: 3pt, inset: 6pt, width: 100%, align(center, t))
    let arr = align(center + horizon, text(14pt, fill: accent, sym.arrow.r))
    grid(columns: (1fr, 14pt, 1fr, 14pt, 1fr, 14pt, 1fr), row-gutter: 10pt, align: horizon,
      b[*molecule.py*\ PySCF: RHF, FCI, CASCI\ integrals $h, (p q|r s)$\ frozen core $arrow.r$ $E_"core", h^"eff"$], arr,
      b[*fermion.py*\ $hat(H) = sum h a^dagger a + 1/2 sum (p q|r s) a^dagger a^dagger a a$\ excitation generators], arr,
      b[*encodings.py*\ JW / parity / BK\ as $bold(q) = A bold(n)$\ *hamiltonian.py*: sectors, tapering], arr,
      b[*pauli.py*\ $(bold(x), bold(z))$ strings\ products, sparse matrices],
      [], [], [], [], [], [], align(center, text(14pt, fill: accent, sym.arrow.b)),
      b[*noise.py*\ QWC shots · compile to CNOT+1q\ peephole · density matrix\ depolarizing · ZNE], align(center + horizon, text(14pt, fill: accent, sym.arrow.l)),
      b[*vqe.py*\ energy · parameter shift\ COBYLA · L-BFGS-B · SPSA\ evaluation counting], align(center + horizon, text(14pt, fill: accent, sym.arrow.l)),
      b[*circuit.py*\ statevector simulator\ Pauli rotations, CNOT, 1q], align(center + horizon, text(14pt, fill: accent, sym.arrow.l)),
      b[*ansatz.py*\ HEA (RY, RZ, CNOT ladder)\ UCCSD (Trotterized)\ circuit tapering],
    )
  },
  caption: [Module structure and data flow. Experiments in `experiments/` compose these
  modules and write JSON to `results/`. Figures and the numbers in this report are generated
  from those files.],
) <fig:arch>

== Key data structures

*Pauli sums.* `PauliSum` is a dictionary from `(x, z)` integer pairs to complex coefficients.
Products use @eq:prod with integer bit operations, so phases are exact (powers of $i$ tracked
mod 4) and no floating-point error builds up during the mapping. `to_sparse()` builds the
$2^N times 2^N$ CSR matrix from @eq:act in one vectorized pass per term. `apply_pauli()` acts on
a state vector without any matrix. The parity signs $(-1)^(|bold(z) and bold(b)|)$ are cached per
$bold(z)$, since the same $Z$-patterns recur thousands of times in UCCSD circuits.

*Fermion operators* are dictionaries from tuples of `(mode, is_creation)` to coefficients.
`Encoding.encode` multiplies the mapped ladder operators term by term. Each mapped ladder
operator is built from the two Majoranas via @eq:binenc and cached.

*Circuits* are lists of three op types: `PauliRotation(key, param, coeff)` meaning
$R_P ("coeff" dot theta_"param")$, `CNOT(c, t)`, and `Gate1(q, U)`. Representing every
parameterized gate as a Pauli rotation lets one shift rule (@eq:pshift-multi) cover both
ansätze. It also lets one compiler (@eq:compile) produce native gates for any ansatz.

== Simulators

*Statevector.* A Pauli rotation costs two vector operations: $cos(phi/2) psi - i sin(phi/2) P psi$,
with $P psi$ an index permutation times a sign vector. A single-qubit gate reshapes the
vector to $(2^(N-q-1), 2, 2^q)$ and contracts with `einsum`. A CNOT is a fixed permutation.
At 10 qubits a full LiH UCCSD circuit (144 rotations) runs in a few milliseconds.

*Density matrix.* $rho$ is stored as a $2N$-qubit vector (@sec:noise-theory), so
$U rho U^dagger$ reuses the statevector kernels on row and column qubits. Each depolarizing
channel is a weighted sum of Pauli-conjugated copies: 3 for one qubit, 15 for two. The cost per
two-qubit gate is $16$ sweeps over $4^N$ amplitudes, which is fine up to the 6 qubits used for
noise studies.

*Shot sampling.* For each QWC group the state (or $rho$) is rotated into the group's
measurement basis, the computational-basis distribution is sampled with
`numpy.random.multinomial`, and every term in the group is evaluated on the same samples.
That reproduces the correlations of @eq:shotvar, as on hardware.

== Correctness tests

#n-tests pytest tests run in about a minute. The most important ones are cross-checks against
code we did not write, or against exact identities:

#result-table(columns: (auto, 1fr), align: (left, left),
  header: ([Test], [What it establishes]),
  [JW / BK vs OpenFermion], [Our Hamiltonian strings equal `jordan_wigner` and `bravyi_kitaev_tree` term for term (H#sub[2]).],
  [CAR], [${a_i, a_j^dagger} = delta_(i j)$, ${a_i, a_j} = 0$ as Pauli sums, for JW, parity, BK on 5 modes.],
  [Sector energies], [Ground energy of our qubit Hamiltonian = PySCF FCI (H#sub[2], H#sub[4]) and CASCI (LiH) to $10^(-8)$ Ha.],
  [HF energy], [$chevron.l bold(b)_"HF" | hat(H) | bold(b)_"HF" chevron.r = E_"RHF"$ in all three encodings.],
  [Tapering], [Tapered Hamiltonian and tapered UCCSD circuit reach the exact energy (H#sub[2], LiH-6q).],
  [UCCSD factors], [Product of Pauli rotations $=$ `expm`$(theta (hat(tau) - hat(tau)^dagger))$ for every excitation.],
  [Parameter shift], [Equals central finite differences to $10^(-7)$ for HEA and UCCSD at random $bold(theta)$.],
  [Compilation], [Native, peephole-optimized and folded circuits reproduce the ideal state (up to global phase).],
  [Noise], [Density matrix with $p = 0$ equals statevector; depolarizing raises the energy; ZNE reduces the error.],
  [Shots], [Estimator is unbiased; the spread scales as $S^(-1 slash 2)$ (ratio at 100 vs 1600 shots in $[3, 5.5]$).],
)

== Reproducibility

All random choices (initial parameters, SPSA perturbations, shot sampling) use explicit
`numpy.random.default_rng(seed)` seeds recorded in the scripts. Package versions are pinned
in `requirements.txt`. Each experiment script writes a JSON file to `results/`. `make_figures.py`
and `report/make_numbers.py` read only those files, and the second generates `report/numbers.typ`.
So every number in this report traces back to a file, and every file traces back to a script.
@sec:repro lists the commands.

== Bugs found during development <sec:bugs>

- *HEA at $bold(theta) = 0$ is not HF.* The first test assumed it was and got $-0.52$ Ha
  instead of $-1.117$ Ha. The CNOT ladder maps the HF bitstring $|0101 chevron.r$ to a
  different basis state. The ansatz was correct and the test was wrong. The docstring now
  states this.
- *Choosing the LiH active space by orbital index* (MOs 1, 2, 5) relies on the RHF orbital
  ordering. We checked that MOs 3 and 4 are the pure, degenerate Li $2p_x$/$2p_y$ pair at
  every bond length from 0.9 to 4.0 Å before relying on it.
