"""Noise models: compilation correctness, noiseless limits, estimator statistics."""
import numpy as np
import pytest

from qvqe.ansatz import hardware_efficient, uccsd
from qvqe.hamiltonian import qubit_problem
from qvqe.molecule import h2, lih
from qvqe.noise import (DepolarizingEnergy, ShotNoiseEnergy, compile_native, fold,
                        native_statevector, qwc_groups, zne)
from qvqe.vqe import EnergyFunction


@pytest.fixture(scope="module")
def lih6():
    p = lih(1.6, "sigma")
    return p, qubit_problem(p)


@pytest.mark.parametrize("kind", ["hea", "uccsd"])
def test_native_compilation_is_exact(lih6, kind):
    _, qp = lih6
    circ = hardware_efficient(6, 2, qp.hf_index) if kind == "hea" else uccsd(3, 1, 1)
    theta = np.random.default_rng(0).normal(size=circ.n_params)
    native = compile_native(circ, theta)
    assert np.allclose(native_statevector(native, 6, circ.initial_index), circ.statevector(theta))
    # folding leaves the ideal state unchanged
    assert np.allclose(native_statevector(fold(native, 3), 6, circ.initial_index), circ.statevector(theta))


def test_qwc_groups_partition_terms(lih6):
    _, qp = lih6
    groups = qwc_groups(qp.hamiltonian)
    flat = [k for g in groups for k in g]
    assert len(flat) == len(set(flat)) == len(qp.hamiltonian) - 1  # all but identity


def test_noiseless_density_matrix_matches_statevector():
    qp = qubit_problem(h2(0.735))
    circ = uccsd(2, 1, 1)
    theta = np.array([0.1, -0.2, 0.3])
    assert DepolarizingEnergy(circ, qp.hamiltonian, 0, 0)(theta) == pytest.approx(
        EnergyFunction(circ, qp.hamiltonian)(theta), abs=1e-10)


def test_depolarizing_raises_energy_and_zne_helps():
    p = h2(0.735)
    qp = qubit_problem(p)
    circ = uccsd(2, 1, 1)
    from qvqe.vqe import run_vqe
    theta = run_vqe(circ, qp.hamiltonian).theta
    e = [DepolarizingEnergy(circ, qp.hamiltonian, 1e-4, 5e-3, s)(theta) for s in (1, 3, 5)]
    assert e[0] > p.e_fci + 1e-4 and e[1] > e[0]
    assert abs(zne(e, (1, 3, 5), 2) - p.e_fci) < abs(e[0] - p.e_fci)


def test_shot_estimator_is_unbiased_with_1_over_sqrt_n_spread():
    qp = qubit_problem(h2(0.735))
    circ = uccsd(2, 1, 1)
    theta = np.array([0.0, 0.0, -0.22])
    exact = EnergyFunction(circ, qp.hamiltonian)(theta)
    samples = {n: np.array([ShotNoiseEnergy(circ, qp.hamiltonian, n, seed=s)(theta) for s in range(200)])
               for n in (100, 1600)}
    for n, x in samples.items():
        assert abs(x.mean() - exact) < 4 * x.std() / np.sqrt(len(x))
    ratio = samples[100].std() / samples[1600].std()
    assert 3.0 < ratio < 5.5  # expected 4
