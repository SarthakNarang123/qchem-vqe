"""Pauli-string algebra using the binary symplectic (x, z) representation.

Conventions used throughout the package
---------------------------------------
* Qubit ``k`` is bit ``k`` of a basis-state index, i.e. qubit 0 is the *least*
  significant bit. The basis state ``|b>`` with ``b = 0b0101`` has qubits 0 and
  2 in state ``|1>``.
* A Pauli string on ``n`` qubits is stored as two integers ``(x, z)``. Bit ``k``
  of ``x`` / ``z`` says whether the operator on qubit ``k`` has an X / Z part:

      (x_k, z_k) = (0,0) -> I, (1,0) -> X, (0,1) -> Z, (1,1) -> Y

  The key ``(x, z)`` always denotes the *Hermitian* label operator (the one you
  would write as e.g. "XYZI"), not the bare product X^x Z^z. The two differ by
  a phase, because Y = i X Z on each qubit:

      P_label(x, z) = i^{popcount(x & z)} * X^x Z^z.

* Multiplying X^x1 Z^z1 X^x2 Z^z2: moving Z^z1 past X^x2 gives a sign
  (-1)^{popcount(z1 & x2)} (Z and X anticommute on every shared qubit), so

      X^x1 Z^z1 X^x2 Z^z2 = (-1)^{|z1 & x2|} X^{x1^x2} Z^{z1^z2}.

  Combining with the label phases above gives :func:`multiply_strings`.

This representation makes products, commutation checks and the action on a
state vector simple integer operations, which keeps the simulator fast enough
in pure NumPy for the ~12 qubits we need.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, Tuple

import numpy as np
import scipy.sparse as sp

PauliKey = Tuple[int, int]  # (x bits, z bits)

_CHAR_TO_BITS = {"I": (0, 0), "X": (1, 0), "Z": (0, 1), "Y": (1, 1)}
_BITS_TO_CHAR = {v: k for k, v in _CHAR_TO_BITS.items()}


def popcount(v: int) -> int:
    """Number of set bits in a non-negative integer."""
    return bin(v).count("1")


def label_to_key(label: str) -> PauliKey:
    """Convert a label such as ``"XIZY"`` to an ``(x, z)`` key.

    The *leftmost* character acts on qubit 0 (reading order = qubit order),
    which is the convention used by OpenFermion-style term printing and is the
    easiest to read in code. (Note: this is the reverse of Qiskit's display.)
    """
    x = z = 0
    for k, ch in enumerate(label.upper()):
        bx, bz = _CHAR_TO_BITS[ch]
        x |= bx << k
        z |= bz << k
    return x, z


def key_to_label(key: PauliKey, n_qubits: int) -> str:
    """Inverse of :func:`label_to_key`; qubit 0 is the leftmost character."""
    x, z = key
    return "".join(_BITS_TO_CHAR[((x >> k) & 1, (z >> k) & 1)] for k in range(n_qubits))


def multiply_strings(a: PauliKey, b: PauliKey) -> Tuple[complex, PauliKey]:
    """Product of two Hermitian Pauli label strings: ``P_a P_b = phase * P_c``.

    Derivation (see module docstring):
        P_a P_b = i^{ya} i^{yb} X^xa Z^za X^xb Z^zb
                = i^{ya + yb} (-1)^{|za & xb|} X^xc Z^zc
                = i^{ya + yb - yc} (-1)^{|za & xb|} P_c
    with ``y = popcount(x & z)`` the number of Y factors and ``c = a XOR b``.
    """
    xa, za = a
    xb, zb = b
    xc, zc = xa ^ xb, za ^ zb
    power = popcount(xa & za) + popcount(xb & zb) - popcount(xc & zc)
    power += 2 * popcount(za & xb)  # (-1) = i^2
    phase = 1j ** (power % 4)
    return phase, (xc, zc)


def strings_commute(a: PauliKey, b: PauliKey) -> bool:
    """Two Pauli strings commute iff their symplectic product is even."""
    xa, za = a
    xb, zb = b
    return (popcount(xa & zb) + popcount(za & xb)) % 2 == 0


@dataclass
class PauliSum:
    """A linear combination of Pauli strings, ``sum_k c_k P_k``.

    ``terms`` maps an ``(x, z)`` key to its complex coefficient. The identity
    string is ``(0, 0)``. Arithmetic returns new objects; nothing is mutated
    in-place except via :meth:`add_term`.
    """

    n_qubits: int
    terms: Dict[PauliKey, complex] = field(default_factory=dict)

    # ---------------------------------------------------------------- creation
    @classmethod
    def identity(cls, n_qubits: int, coeff: complex = 1.0) -> "PauliSum":
        return cls(n_qubits, {(0, 0): complex(coeff)})

    @classmethod
    def from_label(cls, label: str, coeff: complex = 1.0) -> "PauliSum":
        return cls(len(label), {label_to_key(label): complex(coeff)})

    @classmethod
    def from_dict(cls, n_qubits: int, d: Dict[str, complex]) -> "PauliSum":
        out = cls(n_qubits)
        for label, c in d.items():
            out.add_term(label_to_key(label), c)
        return out

    # ------------------------------------------------------------- arithmetic
    def add_term(self, key: PauliKey, coeff: complex) -> None:
        self.terms[key] = self.terms.get(key, 0.0) + complex(coeff)

    def copy(self) -> "PauliSum":
        return PauliSum(self.n_qubits, dict(self.terms))

    def __add__(self, other: "PauliSum") -> "PauliSum":
        self._check(other)
        out = self.copy()
        for k, c in other.terms.items():
            out.add_term(k, c)
        return out

    def __sub__(self, other: "PauliSum") -> "PauliSum":
        return self + other * (-1.0)

    def __mul__(self, other):
        """Scalar multiplication or operator product (``PauliSum * PauliSum``)."""
        if isinstance(other, PauliSum):
            self._check(other)
            out = PauliSum(self.n_qubits)
            for ka, ca in self.terms.items():
                for kb, cb in other.terms.items():
                    phase, kc = multiply_strings(ka, kb)
                    out.add_term(kc, phase * ca * cb)
            return out
        return PauliSum(self.n_qubits, {k: c * other for k, c in self.terms.items()})

    __rmul__ = __mul__

    def dagger(self) -> "PauliSum":
        """Hermitian conjugate: label strings are Hermitian, so conjugate coeffs."""
        return PauliSum(self.n_qubits, {k: np.conj(c) for k, c in self.terms.items()})

    def simplify(self, tol: float = 1e-12) -> "PauliSum":
        """Drop terms with ``|c| < tol``."""
        return PauliSum(self.n_qubits, {k: c for k, c in self.terms.items() if abs(c) >= tol})

    def _check(self, other: "PauliSum") -> None:
        if self.n_qubits != other.n_qubits:
            raise ValueError(f"qubit count mismatch: {self.n_qubits} vs {other.n_qubits}")

    # ------------------------------------------------------------- inspection
    def __len__(self) -> int:
        return len(self.terms)

    def __iter__(self) -> Iterator[Tuple[PauliKey, complex]]:
        return iter(self.terms.items())

    def is_hermitian(self, tol: float = 1e-10) -> bool:
        return all(abs(c.imag) < tol for c in self.terms.values())

    def real(self, tol: float = 1e-10) -> "PauliSum":
        """Return a copy with real coefficients, asserting they were real."""
        if not self.is_hermitian(tol):
            worst = max(abs(c.imag) for c in self.terms.values())
            raise ValueError(f"operator is not Hermitian (max |Im c| = {worst:.3e})")
        return PauliSum(self.n_qubits, {k: complex(c.real) for k, c in self.terms.items()})

    def constant(self) -> complex:
        return self.terms.get((0, 0), 0.0)

    def to_labels(self) -> Dict[str, complex]:
        return {key_to_label(k, self.n_qubits): c for k, c in self.terms.items()}

    def __repr__(self) -> str:
        items = sorted(self.terms.items(), key=lambda kv: -abs(kv[1]))
        shown = ", ".join(f"{c.real:+.6f}{c.imag:+.6f}j*{key_to_label(k, self.n_qubits)}"
                          for k, c in items[:6])
        more = f", ... ({len(items)} terms)" if len(items) > 6 else ""
        return f"PauliSum(n={self.n_qubits}: {shown}{more})"

    # ------------------------------------------------------------- matrices
    def to_sparse(self) -> sp.csr_matrix:
        """Build the 2^n x 2^n sparse matrix of this operator.

        Each Pauli string has exactly one non-zero per column:
            P_label |b> = i^{y} X^x Z^z |b> = i^{y} (-1)^{|z & b|} |b XOR x>.
        """
        dim = 1 << self.n_qubits
        cols = np.arange(dim, dtype=np.int64)
        mat = sp.csr_matrix((dim, dim), dtype=complex)
        rows_all, cols_all, vals_all = [], [], []
        for (x, z), c in self.terms.items():
            phase = (1j) ** (popcount(x & z) % 4)
            vals = c * phase * parity_signs(z, self.n_qubits)
            rows_all.append(cols ^ x)
            cols_all.append(cols)
            vals_all.append(vals)
        if rows_all:
            mat = sp.csr_matrix(
                (np.concatenate(vals_all), (np.concatenate(rows_all), np.concatenate(cols_all))),
                shape=(dim, dim),
            )
        return mat

    def to_dense(self) -> np.ndarray:
        return self.to_sparse().toarray()


_SIGN_CACHE: Dict[Tuple[int, int], np.ndarray] = {}


def parity_signs(z: int, n_qubits: int) -> np.ndarray:
    """Vector ``(-1)^{popcount(z & b)}`` for all basis indices ``b`` (cached)."""
    key = (z, n_qubits)
    if key not in _SIGN_CACHE:
        dim = 1 << n_qubits
        b = np.arange(dim, dtype=np.int64)
        parity = np.zeros(dim, dtype=np.int64)
        masked = b & z
        # popcount parity by folding bits; n_qubits is small
        for k in range(n_qubits):
            parity ^= (masked >> k) & 1
        _SIGN_CACHE[key] = (1 - 2 * parity).astype(float)
    return _SIGN_CACHE[key]


def apply_pauli(key: PauliKey, state: np.ndarray, n_qubits: int) -> np.ndarray:
    """Return ``P_label |state>`` without building a matrix.

    From ``P|b> = i^y (-1)^{|z&b|} |b^x>``: the amplitude at index ``b`` moves
    to index ``b ^ x`` and picks up the phase. Since ``b -> b^x`` is an
    involution, ``(P psi)[b] = i^y (-1)^{|z & (b^x)|} psi[b^x]``.
    """
    x, z = key
    idx = np.arange(1 << n_qubits, dtype=np.int64) ^ x
    phase = (1j) ** (popcount(x & z) % 4)
    return phase * parity_signs(z, n_qubits)[idx] * state[idx]


def expectation(op: PauliSum, state: np.ndarray) -> float:
    """``<psi|H|psi>`` for a Hermitian PauliSum, computed term by term."""
    total = 0.0 + 0.0j
    for key, c in op.terms.items():
        total += c * np.vdot(state, apply_pauli(key, state, op.n_qubits))
    return float(total.real)


def iter_labels(op: PauliSum) -> Iterable[Tuple[str, complex]]:
    for k, c in op.terms.items():
        yield key_to_label(k, op.n_qubits), c
