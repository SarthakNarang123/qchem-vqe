"""Fermion-to-qubit mappings as *binary linear encodings*.

Idea
----
A Fock basis state is a bit vector of occupations ``n`` (bit j = mode j). A
binary encoding stores it on qubits as ``q = A n (mod 2)`` for an invertible
binary matrix ``A``:

* Jordan-Wigner:  A = I                (qubit j = occupation of mode j)
* Parity:         A_jk = 1 for k <= j  (qubit j = parity of modes 0..j)
* Bravyi-Kitaev:  A = Fenwick-tree matrix (qubit j = parity of a dyadic block
                  of modes ending at j), giving O(log n)-weight operators.

Step 1 - Jordan-Wigner in the occupation basis. Define the Majorana operators
``c_j = a_j + a_j^+`` and ``d_j = i(a_j^+ - a_j)``. With Z_{<j} counting the
parity of lower modes (the fermionic sign),

    c_j = Z_{<j} X_j = X^{e_j} Z^{p_j},
    d_j = Z_{<j} Y_j = i X^{e_j} Z^{p_j + e_j},     (Y = iXZ)

with e_j the unit vector and p_j the indicator of modes 0..j-1.

Step 2 - change of basis. The relabeling V|n> = |A n> is a permutation unitary
and conjugates Pauli operators as

    V X^a V^+ = X^{A a},    V Z^b V^+ = Z^{A^{-T} b}    (all mod 2),

because X^a shifts n by a (so q shifts by A a), while Z^b measures
(-1)^{b.n} = (-1)^{b.A^{-1} q} = (-1)^{(A^{-T} b).q}. So every encoding is just
JW followed by this linear map on the symplectic (x, z) bits. Finally

    a_j^+ = (c_j - i d_j) / 2,    a_j = (c_j + i d_j) / 2.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np

from .fermion import FermionOperator
from .pauli import PauliKey, PauliSum, popcount


# ------------------------------------------------------------- encoding matrices
def jw_matrix(n: int) -> np.ndarray:
    return np.eye(n, dtype=np.uint8)


def parity_matrix(n: int) -> np.ndarray:
    return np.tril(np.ones((n, n), dtype=np.uint8))


def bk_matrix(n: int) -> np.ndarray:
    """Fenwick-tree (Bravyi-Kitaev) matrix: qubit j stores the parity of modes
    ``j - lowbit(j+1) + 1 .. j``, where lowbit(v) = v & -v. Lower triangular
    with unit diagonal, hence invertible for any n."""
    a = np.zeros((n, n), dtype=np.uint8)
    for j in range(n):
        low = (j + 1) & -(j + 1)
        a[j, j + 1 - low: j + 1] = 1
    return a


ENCODINGS = {"jw": jw_matrix, "parity": parity_matrix, "bk": bk_matrix}


def gf2_inverse(a: np.ndarray) -> np.ndarray:
    """Inverse of a binary matrix over GF(2) by Gauss-Jordan elimination."""
    n = a.shape[0]
    aug = np.concatenate([a.astype(np.uint8) % 2, np.eye(n, dtype=np.uint8)], axis=1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if aug[r, col]), None)
        if pivot is None:
            raise ValueError("matrix is singular over GF(2)")
        aug[[col, pivot]] = aug[[pivot, col]]
        for r in range(n):
            if r != col and aug[r, col]:
                aug[r] ^= aug[col]
    return aug[:, n:]


def _matvec_bits(mat: np.ndarray, v: int) -> int:
    """(mat @ bits(v)) mod 2, with bit k of the int = vector entry k."""
    n = mat.shape[1]
    vec = np.array([(v >> k) & 1 for k in range(n)], dtype=np.uint8)
    out = (mat.astype(np.int64) @ vec) % 2
    return int(sum(int(b) << k for k, b in enumerate(out)))


class Encoding:
    """A binary encoding of ``n`` fermionic modes on ``n`` qubits."""

    def __init__(self, name: str, n_modes: int):
        if name not in ENCODINGS:
            raise ValueError(f"unknown encoding {name!r}; choose from {list(ENCODINGS)}")
        self.name = name
        self.n = n_modes
        self.A = ENCODINGS[name](n_modes)
        self.A_inv_T = gf2_inverse(self.A).T
        self._ladder_cache: Dict[Tuple[int, bool], PauliSum] = {}

    # ---- symplectic transform: occupation-basis X^a Z^b -> qubit X^{Aa} Z^{A^-T b}
    def _xz_to_paulisum(self, coeff: complex, a: int, b: int) -> PauliSum:
        x = _matvec_bits(self.A, a)
        z = _matvec_bits(self.A_inv_T, b)
        # X^x Z^z = i^{-y} P_label(x, z), with y = number of Y's
        return PauliSum(self.n, {(x, z): coeff * (1j) ** (-popcount(x & z) % 4)})

    def majoranas(self, j: int) -> Tuple[PauliSum, PauliSum]:
        e = 1 << j
        p = e - 1  # modes 0..j-1
        c = self._xz_to_paulisum(1.0, e, p)
        d = self._xz_to_paulisum(1j, e, p | e)
        return c, d

    def ladder(self, j: int, creation: bool) -> PauliSum:
        key = (j, creation)
        if key not in self._ladder_cache:
            c, d = self.majoranas(j)
            sign = -1j if creation else 1j
            self._ladder_cache[key] = (c + d * sign) * 0.5
        return self._ladder_cache[key]

    def encode(self, op: FermionOperator) -> PauliSum:
        """Map a FermionOperator to a PauliSum (products of mapped ladders)."""
        if op.n_modes != self.n:
            raise ValueError("mode count mismatch")
        out = PauliSum(self.n)
        for term, coeff in op.terms.items():
            prod = PauliSum.identity(self.n, coeff)
            for mode, cre in term:
                prod = prod * self.ladder(mode, cre)
            out = out + prod
        return out.simplify()

    def encode_state(self, occupied_modes) -> int:
        """Computational-basis index of the qubit state encoding a Fock state."""
        n_bits = sum(1 << m for m in occupied_modes)
        return _matvec_bits(self.A, n_bits)


def encode(op: FermionOperator, name: str = "jw") -> PauliSum:
    return Encoding(name, op.n_modes).encode(op)
