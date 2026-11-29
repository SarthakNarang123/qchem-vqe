"""Qubit Hamiltonians, sector-restricted exact diagonalization, and tapering."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np
import scipy.sparse.linalg as spla

from .encodings import Encoding
from .fermion import molecular_hamiltonian, number_operator
from .molecule import MolecularProblem
from .pauli import PauliSum, popcount


@dataclass
class QubitProblem:
    """Everything the VQE needs: the qubit Hamiltonian and how to prepare HF."""

    hamiltonian: PauliSum
    n_qubits: int
    hf_index: int                 # computational-basis index of the HF state
    encoding: str
    n_alpha_op: PauliSum          # number operators (Z-only in any binary encoding)
    n_beta_op: PauliSum
    n_alpha: int
    n_beta: int
    tapered: bool = False


def qubit_problem(problem: MolecularProblem, encoding: str = "jw") -> QubitProblem:
    m = problem.n_orbitals
    enc = Encoding(encoding, 2 * m)
    ferm = molecular_hamiltonian(problem.e_core, problem.h1, problem.eri)
    ham = enc.encode(ferm).real()
    occ = list(range(problem.n_alpha)) + [m + i for i in range(problem.n_beta)]
    return QubitProblem(
        hamiltonian=ham,
        n_qubits=2 * m,
        hf_index=enc.encode_state(occ),
        encoding=encoding,
        n_alpha_op=enc.encode(number_operator(range(m), 2 * m)).real(),
        n_beta_op=enc.encode(number_operator(range(m, 2 * m), 2 * m)).real(),
        n_alpha=problem.n_alpha,
        n_beta=problem.n_beta,
    )


def diagonal(op: PauliSum) -> np.ndarray:
    """Diagonal of a Z-only operator as a vector over basis states."""
    if any(x for (x, _z) in op.terms):
        raise ValueError("operator is not diagonal (has X/Y components)")
    return np.real(op.to_sparse().diagonal())


def sector_ground_state(qp: QubitProblem):
    """Lowest eigenpair restricted to the (n_alpha, n_beta) particle sector.

    The full 2^n Fock space contains every electron number; the global minimum
    can belong to a different charge state, so we diagonalize only inside the
    physical sector. Returns (energy, full-length state vector).
    """
    na, nb = diagonal(qp.n_alpha_op), diagonal(qp.n_beta_op)
    idx = np.where((np.rint(na) == qp.n_alpha) & (np.rint(nb) == qp.n_beta))[0]
    h = qp.hamiltonian.to_sparse()[np.ix_(idx, idx)]
    if len(idx) <= 512:
        w, v = np.linalg.eigh(h.toarray())
    else:
        w, v = spla.eigsh(h, k=1, which="SA")
    psi = np.zeros(1 << qp.n_qubits, dtype=complex)
    psi[idx] = v[:, 0]
    return float(w[0]), psi


def taper_key(key, fixed: Dict[int, int], n_qubits: int):
    """Taper one Pauli string. Returns (sign, new key on the kept qubits).

    ``fixed`` maps qubit -> eigenvalue (+1 or -1). Each removed qubit must
    carry I or Z; a Z is replaced by its eigenvalue. Raises if the string has
    X/Y on a removed qubit, since then that qubit's Z is not a symmetry.
    """
    x, z = key
    sign = 1
    for q, ev in fixed.items():
        if (x >> q) & 1:
            raise ValueError(f"qubit {q} is not a Z2 symmetry of this operator")
        if (z >> q) & 1:
            sign *= ev
    keep = [q for q in range(n_qubits) if q not in fixed]
    nx = sum(((x >> q) & 1) << i for i, q in enumerate(keep))
    nz = sum(((z >> q) & 1) << i for i, q in enumerate(keep))
    return sign, (nx, nz)


def taper(op: PauliSum, fixed: Dict[int, int]) -> PauliSum:
    """Remove qubits on which ``op`` acts only as I or Z (see
    :func:`taper_key`). The remaining qubits are renumbered in order."""
    out = PauliSum(op.n_qubits - len(fixed))
    for key, c in op.terms.items():
        sign, new = taper_key(key, fixed, op.n_qubits)
        out.add_term(new, sign * c)
    return out.simplify()


def parity_symmetry_qubits(problem: MolecularProblem) -> Dict[int, int]:
    """The two parity-encoding qubits fixed by particle-number conservation:
    qubit m-1 = (-1)^{N_alpha}, qubit 2m-1 = (-1)^{N_alpha + N_beta}."""
    m = problem.n_orbitals
    return {m - 1: (-1) ** problem.n_alpha, 2 * m - 1: (-1) ** (problem.n_alpha + problem.n_beta)}


def parity_tapered(problem: MolecularProblem) -> QubitProblem:
    """Parity encoding + two-qubit reduction.

    With block spin ordering, parity-qubit m-1 = (-1)^{N_alpha} and qubit 2m-1 =
    (-1)^{N_alpha + N_beta} as Z eigenvalues. Both particle numbers are
    conserved, so these qubits can be replaced by their eigenvalues.
    """
    qp = qubit_problem(problem, "parity")
    m = problem.n_orbitals
    fixed = parity_symmetry_qubits(problem)
    keep = [q for q in range(2 * m) if q not in fixed]
    hf = sum(((qp.hf_index >> q) & 1) << i for i, q in enumerate(keep))
    return QubitProblem(taper(qp.hamiltonian, fixed), 2 * m - 2, hf, "parity-tapered",
                        taper(qp.n_alpha_op, fixed), taper(qp.n_beta_op, fixed),
                        problem.n_alpha, problem.n_beta, tapered=True)
