"""A minimal statevector simulator built around Pauli rotations.

Every parameterized gate is a Pauli rotation

    R_P(phi) = exp(-i phi/2 P) = cos(phi/2) I - i sin(phi/2) P,     (P^2 = I)

with angle ``phi = coeff * theta[param]``. This covers RY/RZ (P = Y_k, Z_k) and
every UCCSD factor (multi-qubit P from the Jordan-Wigner strings), and it
makes the parameter-shift rule uniform (see ``gradients.py``). Fixed gates are
CNOTs and arbitrary single-qubit unitaries.

The state is a complex vector of length 2^n; qubit k = bit k of the index.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple, Union

import numpy as np

from .pauli import PauliKey, apply_pauli, key_to_label


@dataclass(frozen=True)
class PauliRotation:
    key: PauliKey            # Hermitian Pauli label string as (x, z)
    param: Optional[int]     # index into the parameter vector (None = fixed angle)
    coeff: float = 1.0       # phi = coeff * theta[param]   (or phi = coeff if fixed)


@dataclass(frozen=True)
class CNOT:
    control: int
    target: int


@dataclass(frozen=True)
class Gate1:
    qubit: int
    matrix: np.ndarray       # 2x2 unitary
    name: str = "U"


Op = Union[PauliRotation, CNOT, Gate1]


def apply_rotation(key: PauliKey, phi: float, state: np.ndarray, n: int) -> np.ndarray:
    return np.cos(phi / 2) * state - 1j * np.sin(phi / 2) * apply_pauli(key, state, n)


def apply_gate1(matrix: np.ndarray, q: int, state: np.ndarray, n: int) -> np.ndarray:
    """Apply a 2x2 unitary to qubit q. Reshape so axis 1 is qubit q's bit."""
    psi = state.reshape(1 << (n - q - 1), 2, 1 << q)
    return np.einsum("ab,ibj->iaj", matrix, psi).reshape(-1)


def apply_cnot(c: int, t: int, state: np.ndarray, n: int) -> np.ndarray:
    idx = np.arange(1 << n)
    src = np.where((idx >> c) & 1, idx ^ (1 << t), idx)  # permutation, self-inverse
    return state[src]


@dataclass
class Circuit:
    n_qubits: int
    n_params: int
    initial_index: int = 0                  # computational basis input state
    ops: List[Op] = field(default_factory=list)

    def apply_op(self, op: Op, state: np.ndarray, theta: np.ndarray, delta: float = 0.0) -> np.ndarray:
        n = self.n_qubits
        if isinstance(op, PauliRotation):
            phi = op.coeff * (theta[op.param] if op.param is not None else 1.0) + delta
            return apply_rotation(op.key, phi, state, n)
        if isinstance(op, CNOT):
            return apply_cnot(op.control, op.target, state, n)
        return apply_gate1(op.matrix, op.qubit, state, n)

    def initial_state(self) -> np.ndarray:
        psi = np.zeros(1 << self.n_qubits, dtype=complex)
        psi[self.initial_index] = 1.0
        return psi

    def statevector(self, theta, shift: Optional[Tuple[int, float]] = None) -> np.ndarray:
        """Run the circuit. ``shift=(i, delta)`` adds ``delta`` to op i's angle."""
        theta = np.asarray(theta, dtype=float)
        psi = self.initial_state()
        for i, op in enumerate(self.ops):
            d = shift[1] if shift is not None and shift[0] == i else 0.0
            psi = self.apply_op(op, psi, theta, d)
        return psi

    # -------------------------------------------------------------- stats
    def parameterized_ops(self) -> List[int]:
        return [i for i, op in enumerate(self.ops) if isinstance(op, PauliRotation) and op.param is not None]

    def describe(self) -> str:
        lines = []
        for op in self.ops:
            if isinstance(op, PauliRotation):
                lines.append(f"R[{key_to_label(op.key, self.n_qubits)}](theta{op.param}*{op.coeff:+.3f})")
            elif isinstance(op, CNOT):
                lines.append(f"CNOT({op.control}->{op.target})")
            else:
                lines.append(f"{op.name}(q{op.qubit})")
        return "\n".join(lines)
