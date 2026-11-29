"""Check the (x, z) Pauli algebra against explicit 2x2 Kronecker-product matrices."""
import itertools
import numpy as np
from qvqe.pauli import PauliSum, apply_pauli, label_to_key, multiply_strings, strings_commute

_M = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]),
      "Z": np.diag([1, -1])}


def dense(label: str) -> np.ndarray:
    """Matrix with qubit 0 = least-significant bit (so it is the rightmost kron factor)."""
    out = np.array([[1.0]])
    for ch in label:  # label[0] acts on qubit 0
        out = np.kron(_M[ch], out)
    return out


def test_matrices_and_products_match_kron():
    labels = ["".join(p) for p in itertools.product("IXYZ", repeat=2)]
    for a in labels:
        assert np.allclose(PauliSum.from_label(a).to_dense(), dense(a))
        for b in labels:
            phase, kc = multiply_strings(label_to_key(a), label_to_key(b))
            prod = (PauliSum(2, {kc: phase})).to_dense()
            assert np.allclose(prod, dense(a) @ dense(b))
            commute = np.allclose(dense(a) @ dense(b), dense(b) @ dense(a))
            assert strings_commute(label_to_key(a), label_to_key(b)) == commute


def test_apply_pauli_matches_matrix():
    rng = np.random.default_rng(0)
    psi = rng.normal(size=8) + 1j * rng.normal(size=8)
    for label in ["XYZ", "YYI", "ZIX", "IYX"]:
        assert np.allclose(apply_pauli(label_to_key(label), psi, 3), dense(label) @ psi)
