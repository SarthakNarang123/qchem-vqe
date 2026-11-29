"""Simulator gates, ansatz construction, gradients, and optimizers."""
import numpy as np
import pytest
from scipy.linalg import expm

from qvqe.ansatz import hardware_efficient, uccsd, uccsd_excitations
from qvqe.circuit import apply_cnot, apply_gate1
from qvqe.encodings import Encoding
from qvqe.fermion import excitation_generator
from qvqe.hamiltonian import qubit_problem
from qvqe.molecule import h2, lih
from qvqe.vqe import EnergyFunction, finite_difference_gradient, parameter_shift_gradient, run_vqe

RY = lambda t: np.array([[np.cos(t / 2), -np.sin(t / 2)], [np.sin(t / 2), np.cos(t / 2)]])


def kron_on(mat, q, n):
    """Dense matrix of a 1-qubit gate on qubit q (qubit 0 = rightmost factor)."""
    out = np.array([[1.0]])
    for k in reversed(range(n)):
        out = np.kron(out, mat if k == q else np.eye(2))
    return out


@pytest.fixture(scope="module")
def h2qp():
    p = h2(0.735)
    return p, qubit_problem(p)


def test_gate1_and_cnot_match_dense():
    rng = np.random.default_rng(1)
    psi = rng.normal(size=8) + 1j * rng.normal(size=8)
    for q in range(3):
        assert np.allclose(apply_gate1(RY(0.7), q, psi, 3), kron_on(RY(0.7), q, 3) @ psi)
    # CNOT(0->2): flips bit 2 when bit 0 is set
    out = apply_cnot(0, 2, np.eye(8)[:, 0b001], 3)
    assert np.argmax(abs(out)) == 0b101


def test_uccsd_factor_equals_matrix_exponential():
    """Product of Pauli rotations == expm(theta * (T - T^+)) for each excitation."""
    n_orb, n = 3, 6
    enc = Encoding("jw", n)
    circ = uccsd(n_orb, 1, 1)
    theta = 0.37
    for k, (o, v) in enumerate(uccsd_excitations(n_orb, 1, 1)):
        gen = enc.encode(excitation_generator(o, v, n)).to_dense()
        psi0 = np.random.default_rng(k).normal(size=2 ** n).astype(complex)
        psi = psi0.copy()
        for op in circ.ops:
            if op.param == k:
                psi = circ.apply_op(op, psi, np.full(circ.n_params, theta))
        assert np.allclose(psi, expm(theta * gen) @ psi0)


def test_uccsd_preserves_particle_number(h2qp):
    _, qp = h2qp
    circ = uccsd(2, 1, 1)
    psi = circ.statevector(np.random.default_rng(0).normal(size=circ.n_params))
    na = qp.n_alpha_op.to_sparse()
    assert np.vdot(psi, na @ psi).real == pytest.approx(1.0)


@pytest.mark.parametrize("kind", ["hea", "uccsd"])
def test_parameter_shift_matches_finite_difference(kind):
    p = lih(1.6, "sigma")
    qp = qubit_problem(p)
    circ = hardware_efficient(6, 2, qp.hf_index) if kind == "hea" else uccsd(3, 1, 1)
    f = EnergyFunction(circ, qp.hamiltonian)
    theta = np.random.default_rng(3).normal(scale=0.5, size=circ.n_params)
    assert np.allclose(parameter_shift_gradient(f, theta), finite_difference_gradient(f, theta), atol=1e-7)


def test_theta_zero_gives_hartree_fock(h2qp):
    p, qp = h2qp
    circ = uccsd(2, 1, 1)
    assert EnergyFunction(circ, qp.hamiltonian)(np.zeros(circ.n_params)) == pytest.approx(p.e_hf)


@pytest.mark.parametrize("method", ["lbfgsb", "cobyla"])
def test_vqe_reaches_fci_for_h2(h2qp, method):
    p, qp = h2qp
    res = run_vqe(uccsd(2, 1, 1), qp.hamiltonian, method)
    assert res.energy == pytest.approx(p.e_fci, abs=1e-6)


def test_spsa_improves_on_hf(h2qp):
    p, qp = h2qp
    res = run_vqe(uccsd(2, 1, 1), qp.hamiltonian, "spsa", maxiter=200)
    assert res.energy < p.e_hf - 0.01
    assert res.n_evals == 2 * 200 + 2 * 10  # iterations + calibration
