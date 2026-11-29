"""Noise models: finite-shot measurement and gate-level depolarizing noise.

1. Shot noise. Hamiltonian terms are split into qubit-wise commuting (QWC)
   groups; each group is measured in one rotated basis with ``shots`` samples,
   and every term in the group is estimated from those same samples (so terms
   in a group share, and correlate through, their samples - like hardware).

2. Depolarizing noise. Each Pauli rotation is compiled to native gates
   (basis changes, a CNOT ladder, one RZ). The circuit is then run on a
   density matrix, applying a 1-qubit depolarizing channel (prob. p1) after
   every 1-qubit gate and a 2-qubit one (prob. p2) after every CNOT:

       D1(rho) = (1 - p) rho + p/3  sum_{P in X,Y,Z}  P rho P
       D2(rho) = (1 - p) rho + p/15 sum_{P,Q != I,I} (P x Q) rho (P x Q)

3. Zero-noise extrapolation (ZNE). Global unitary folding U -> U (U^+ U)^k
   multiplies the noise by lambda = 2k + 1 while leaving the ideal unitary
   unchanged; energies at lambda = 1, 3, 5 are extrapolated to lambda = 0.
"""

from __future__ import annotations

from itertools import product
from typing import List, Sequence, Tuple

import numpy as np

from .circuit import CNOT, Circuit, Gate1, PauliRotation, apply_cnot, apply_gate1
from .pauli import PauliKey, PauliSum, parity_signs

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
SDG = np.diag([1, -1j])


def rz(phi: float) -> np.ndarray:
    return np.diag([np.exp(-1j * phi / 2), np.exp(1j * phi / 2)])


# ======================================================== shot-noise estimator
def qwc_groups(op: PauliSum) -> List[List[PauliKey]]:
    """Greedy grouping into qubit-wise commuting sets (identity excluded).

    Two strings are QWC iff on every qubit they are equal or one is I. Terms
    are sorted by |coeff| so the big terms seed the groups.
    """
    groups: List[Tuple[int, int, List[PauliKey]]] = []  # (x, z) union basis + members
    for key, _c in sorted(op.terms.items(), key=lambda kv: -abs(kv[1])):
        if key == (0, 0):
            continue
        x, z = key
        for gi, (gx, gz, members) in enumerate(groups):
            support = (x | z) & (gx | gz)
            if ((x ^ gx) & support) == 0 and ((z ^ gz) & support) == 0:
                groups[gi] = (gx | x, gz | z, members + [key])
                break
        else:
            groups.append((x, z, [key]))
    return [g[2] for g in groups]


class ShotNoiseEnergy:
    """Unbiased finite-shot energy estimator for a statevector circuit."""

    def __init__(self, circuit: Circuit, hamiltonian: PauliSum, shots: int, seed: int = 0):
        self.circuit, self.H, self.shots = circuit, hamiltonian, shots
        self.groups = qwc_groups(hamiltonian)
        self.rng = np.random.default_rng(seed)
        n = hamiltonian.n_qubits
        # per group: the basis-change gates and, per term, its Z-mask after rotation
        self.plans = []
        for members in self.groups:
            bx = bz = 0
            for x, z in members:
                bx |= x
                bz |= z
            gates = []
            for q in range(n):
                if (bx >> q) & 1:  # X or Y on this qubit -> rotate to Z basis
                    gates.append((q, H @ SDG if (bz >> q) & 1 else H))
            self.plans.append((gates, [(x | z) for x, z in members]))

    @property
    def total_shots(self) -> int:
        return self.shots * len(self.groups)

    def estimate_from_state(self, psi: np.ndarray) -> float:
        n = self.H.n_qubits

        def probs(gates):
            phi = psi
            for q, u in gates:
                phi = apply_gate1(u, q, phi, n)
            return np.abs(phi) ** 2

        return self._estimate(probs)

    def estimate_from_density_matrix(self, rho: np.ndarray) -> float:
        """Sample from a (noisy) density matrix. The measurement-basis
        rotations are applied noiselessly; readout error is not modeled."""
        n = self.H.n_qubits
        sim = DensityMatrixSimulator(n, 0.0, 0.0)

        def probs(gates):
            r = rho.reshape(-1)
            for q, u in gates:
                r = sim._u1(r, u, q)
            return np.clip(np.real(np.diagonal(r.reshape(1 << n, 1 << n))), 0, None)

        return self._estimate(probs)

    def _estimate(self, probs_for) -> float:
        """Sum of sampled term averages; ``probs_for(gates)`` returns the
        computational-basis distribution after the group's basis change."""
        n = self.H.n_qubits
        e = self.H.constant().real
        for (gates, masks), members in zip(self.plans, self.groups):
            probs = probs_for(gates)
            counts = self.rng.multinomial(self.shots, probs / probs.sum())
            for key, mask in zip(members, masks):
                # after rotation the term is Z^mask: eigenvalue (-1)^{|mask & b|}
                e += self.H.terms[key].real * counts @ parity_signs(mask, n) / self.shots
        return float(e)

    def __call__(self, theta) -> float:
        return self.estimate_from_state(self.circuit.statevector(theta))


# ===================================================== native-gate compilation
def compile_native(circuit: Circuit, theta) -> List[object]:
    """Lower every Pauli rotation to {1-qubit gates, CNOT} at concrete angles.

    exp(-i phi/2 P) = B^+ [CNOT ladder] RZ(phi) [CNOT ladder]^+ B, where B maps
    each X to Z (Hadamard) and each Y to Z (H S^+), and the ladder accumulates
    the parity of the support qubits onto the last one.
    """
    theta = np.asarray(theta, dtype=float)
    native: List[object] = []
    for op in circuit.ops:
        if not isinstance(op, PauliRotation):
            native.append(op)
            continue
        phi = op.coeff * (theta[op.param] if op.param is not None else 1.0)
        x, z = op.key
        support = [q for q in range(circuit.n_qubits) if ((x | z) >> q) & 1]
        basis = []
        for q in support:
            if (x >> q) & 1:
                basis.append((q, H @ SDG if (z >> q) & 1 else H))
        ladder = [CNOT(a, b) for a, b in zip(support, support[1:])]
        native += [Gate1(q, u, "B") for q, u in basis]
        native += ladder
        native.append(Gate1(support[-1], rz(phi), "RZ"))
        native += ladder[::-1]
        native += [Gate1(q, u.conj().T, "B+") for q, u in basis]
    return native


def native_statevector(native: Sequence[object], n: int, initial_index: int) -> np.ndarray:
    psi = np.zeros(1 << n, dtype=complex)
    psi[initial_index] = 1.0
    for g in native:
        psi = apply_cnot(g.control, g.target, psi, n) if isinstance(g, CNOT) else apply_gate1(g.matrix, g.qubit, psi, n)
    return psi


def gate_counts(native: Sequence[object]) -> dict:
    n2 = sum(isinstance(g, CNOT) for g in native)
    return {"cnot": n2, "one_qubit": len(native) - n2}


def peephole(native: Sequence[object], tol: float = 1e-10) -> List[object]:
    """Cancel and merge adjacent gates (a simple peephole optimizer).

    Walk the gate list keeping, per qubit, a stack of the output gates that
    touch it:
    * two 1-qubit gates adjacent on a qubit are multiplied into one; if the
      product is the identity (up to global phase), both disappear;
    * two identical CNOTs adjacent on both their qubits cancel.
    A cancellation can expose a new adjacent pair (B+ CNOT CNOT B -> nothing),
    which the stacks handle naturally. The output equals the input up to a
    global phase. Commuting gates are never reordered, so it is not optimal.
    """
    out: List[object] = []
    stacks: dict = {}

    def top(q):
        st = stacks.get(q)
        return st[-1] if st else None

    for g in native:
        if isinstance(g, CNOT):
            j = top(g.control)
            prev = out[j] if j is not None else None
            if (j is not None and j == top(g.target) and isinstance(prev, CNOT)
                    and (prev.control, prev.target) == (g.control, g.target)):
                out[j] = None
                stacks[g.control].pop()
                stacks[g.target].pop()
                continue
            out.append(g)
            for q in (g.control, g.target):
                stacks.setdefault(q, []).append(len(out) - 1)
        else:
            j = top(g.qubit)
            if j is not None and isinstance(out[j], Gate1):
                m = g.matrix @ out[j].matrix
                if abs(m[0, 1]) < tol and abs(m[1, 0]) < tol and abs(m[0, 0] - m[1, 1]) < tol:
                    out[j] = None
                    stacks[g.qubit].pop()
                else:
                    out[j] = Gate1(g.qubit, m, "U")
                continue
            out.append(g)
            stacks.setdefault(g.qubit, []).append(len(out) - 1)
    return [g for g in out if g is not None]


def fold(native: Sequence[object], scale: int) -> List[object]:
    """Global folding U (U^+ U)^k for odd ``scale = 2k + 1``."""
    if scale % 2 != 1:
        raise ValueError("scale must be odd")
    inverse = [g if isinstance(g, CNOT) else Gate1(g.qubit, g.matrix.conj().T, g.name + "+")
               for g in reversed(native)]
    out = list(native)
    for _ in range((scale - 1) // 2):
        out += inverse + list(native)
    return out


# ====================================================== density-matrix simulator
class DensityMatrixSimulator:
    """rho is stored flattened as a 2n-qubit vector: index = row * 2^n + col,
    so qubit q of the column lives at bit q and of the row at bit q + n.
    Then U rho U^+ = (U on row bits) (conj(U) on column bits)."""

    def __init__(self, n_qubits: int, p1: float, p2: float):
        self.n, self.p1, self.p2 = n_qubits, p1, p2
        self._paulis2 = [(a, b) for a, b in product((I2, X, Y, Z), repeat=2)][1:]

    def _u1(self, rho, u, q):
        rho = apply_gate1(u, q + self.n, rho, 2 * self.n)
        return apply_gate1(u.conj(), q, rho, 2 * self.n)

    def _cnot(self, rho, c, t):
        rho = apply_cnot(c + self.n, t + self.n, rho, 2 * self.n)
        return apply_cnot(c, t, rho, 2 * self.n)

    def _depol1(self, rho, q):
        if self.p1 == 0:
            return rho
        mix = sum(self._u1(rho, P, q) for P in (X, Y, Z))
        return (1 - self.p1) * rho + self.p1 / 3 * mix

    def _depol2(self, rho, a, b):
        if self.p2 == 0:
            return rho
        mix = 0
        for pa, pb in self._paulis2:
            mix = mix + self._u1(self._u1(rho, pa, a), pb, b)
        return (1 - self.p2) * rho + self.p2 / 15 * mix

    def run(self, native: Sequence[object], initial_index: int) -> np.ndarray:
        dim = 1 << self.n
        rho = np.zeros(dim * dim, dtype=complex)
        rho[initial_index * dim + initial_index] = 1.0
        for g in native:
            if isinstance(g, CNOT):
                rho = self._depol2(self._cnot(rho, g.control, g.target), g.control, g.target)
            else:
                rho = self._depol1(self._u1(rho, g.matrix, g.qubit), g.qubit)
        return rho.reshape(dim, dim)


class DepolarizingEnergy:
    """Energy Tr(H rho(theta)) under gate-level depolarizing noise (exact
    expectation, i.e. infinite shots), optionally with folded noise scale."""

    def __init__(self, circuit: Circuit, hamiltonian: PauliSum, p1: float, p2: float, scale: int = 1,
                 optimize: bool = False):
        self.circuit, self.scale, self.optimize = circuit, scale, optimize
        self.H = hamiltonian.to_sparse()
        self.sim = DensityMatrixSimulator(circuit.n_qubits, p1, p2)

    def native(self, theta) -> List[object]:
        """Compiled (optionally peephole-optimized), then folded gate list."""
        nat = compile_native(self.circuit, theta)
        return fold(peephole(nat) if self.optimize else nat, self.scale)

    def density_matrix(self, theta) -> np.ndarray:
        return self.sim.run(self.native(theta), self.circuit.initial_index)

    def __call__(self, theta) -> float:
        return float((self.H @ self.density_matrix(theta)).trace().real)


def zne(energies: Sequence[float], scales: Sequence[int], order: int = 1) -> float:
    """Polynomial (order 1 = linear, order len-1 = Richardson) extrapolation to 0."""
    coeffs = np.polyfit(np.asarray(scales, float), np.asarray(energies, float), order)
    return float(np.polyval(coeffs, 0.0))
