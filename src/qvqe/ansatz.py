"""Ansatz circuits: hardware-efficient (HEA) and UCCSD."""

from __future__ import annotations

from itertools import combinations
from typing import List, Tuple

from .circuit import CNOT, Circuit, PauliRotation
from .encodings import Encoding
from .fermion import excitation_generator
from .pauli import label_to_key, strings_commute


def hardware_efficient(n_qubits: int, layers: int, initial_index: int = 0) -> Circuit:
    """Layers of [RY, RZ on every qubit] + linear CNOT ladder, then a final
    RY/RZ layer. 2 n (layers + 1) parameters. Starts from ``initial_index``
    (we pass the HF bitstring). Note theta = 0 is NOT the HF energy: the CNOT
    ladder permutes basis states, so the HF bitstring is mapped elsewhere.
    The HEA makes no use of particle-number or spin symmetry."""
    circ = Circuit(n_qubits, 2 * n_qubits * (layers + 1), initial_index)
    p = 0

    def rotation_layer():
        nonlocal p
        for q in range(n_qubits):
            for axis in "YZ":
                label = "I" * q + axis + "I" * (n_qubits - q - 1)
                circ.ops.append(PauliRotation(label_to_key(label), p))
                p += 1

    for _ in range(layers):
        rotation_layer()
        for q in range(n_qubits - 1):
            circ.ops.append(CNOT(q, q + 1))
    rotation_layer()
    return circ


def uccsd_excitations(n_orbitals: int, n_alpha: int, n_beta: int) -> List[Tuple[tuple, tuple]]:
    """Spin-conserving singles and doubles from the HF reference (block order).

    Returns a list of (occupied modes, virtual modes). Doubles come first, then
    singles (an ordering choice; the Trotterized product is order dependent).
    """
    m = n_orbitals
    occ_a, vir_a = list(range(n_alpha)), list(range(n_alpha, m))
    occ_b = [m + i for i in range(n_beta)]
    vir_b = [m + i for i in range(n_beta, m)]
    doubles = []
    for occ, vir in ((occ_a, vir_a), (occ_b, vir_b)):        # same-spin
        for i, j in combinations(occ, 2):
            for a, b in combinations(vir, 2):
                doubles.append(((i, j), (a, b)))
    for i in occ_a:                                          # opposite-spin
        for j in occ_b:
            for a in vir_a:
                for b in vir_b:
                    doubles.append(((i, j), (a, b)))
    singles = [((i,), (a,)) for i in occ_a for a in vir_a] + [((i,), (a,)) for i in occ_b for a in vir_b]
    return doubles + singles


def uccsd(n_orbitals: int, n_alpha: int, n_beta: int, encoding: str = "jw",
          order: str = "doubles-first") -> Circuit:
    """Disentangled (first-order Trotterized) UCCSD:

        |psi> = prod_k exp(theta_k (T_k - T_k^+)) |HF>.

    Each anti-Hermitian generator maps to G = i sum_j r_j P_j with real r_j and
    mutually commuting P_j, so exp(theta G) = prod_j exp(i theta r_j P_j)
    exactly, i.e. Pauli rotations with angle coefficient -2 r_j.
    """
    n = 2 * n_orbitals
    enc = Encoding(encoding, n)
    occ = list(range(n_alpha)) + [n_orbitals + i for i in range(n_beta)]
    excs = uccsd_excitations(n_orbitals, n_alpha, n_beta)
    n_doubles = sum(len(o) == 2 for o, _ in excs)
    if order == "singles-first":
        excs = excs[n_doubles:] + excs[:n_doubles]
    elif order == "reversed":
        excs = excs[::-1]
    elif order != "doubles-first":
        raise ValueError(f"unknown order {order!r}")
    circ = Circuit(n, len(excs), enc.encode_state(occ))
    for k, (o, v) in enumerate(excs):
        gen = enc.encode(excitation_generator(o, v, n))
        keys = list(gen.terms)
        assert all(strings_commute(a, b) for a in keys for b in keys), "non-commuting generator"
        for key, c in gen.terms.items():
            assert abs(c.real) < 1e-12, "generator must be anti-Hermitian"
            circ.ops.append(PauliRotation(key, k, -2.0 * c.imag))
    return circ


def taper_circuit(circ: Circuit, fixed, hf_index: int) -> Circuit:
    """Apply qubit tapering to a circuit made only of Pauli rotations.

    Valid when every rotation's Pauli string has only I/Z on the removed
    qubits (true for number-conserving excitations in the parity encoding)
    and the input state is an eigenstate of those Z's. Each such Z is then
    replaced by its eigenvalue; a -1 flips the sign of the rotation angle.
    """
    from .hamiltonian import taper_key  # local import avoids a module cycle

    out = Circuit(circ.n_qubits - len(fixed), circ.n_params, hf_index)
    for op in circ.ops:
        if not isinstance(op, PauliRotation):
            raise ValueError("only Pauli-rotation circuits can be tapered")
        sign, key = taper_key(op.key, fixed, circ.n_qubits)
        out.ops.append(PauliRotation(key, op.param, sign * op.coeff))
    return out
