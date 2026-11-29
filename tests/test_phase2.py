"""Phase-2 additions: peephole compilation, density-matrix sampling, tapered UCCSD, H4."""
import numpy as np
import pytest

from qvqe.ansatz import taper_circuit, uccsd
from qvqe.hamiltonian import parity_symmetry_qubits, parity_tapered, qubit_problem, sector_ground_state
from qvqe.molecule import h2, h4_chain, lih
from qvqe.noise import (DepolarizingEnergy, ShotNoiseEnergy, compile_native, gate_counts,
                        native_statevector, peephole)
from qvqe.vqe import run_vqe


def test_peephole_preserves_state_and_removes_cnots():
    circ = uccsd(3, 1, 1)
    theta = np.random.default_rng(1).normal(size=circ.n_params)
    nat = compile_native(circ, theta)
    opt = peephole(nat)
    a = native_statevector(nat, 6, circ.initial_index)
    b = native_statevector(opt, 6, circ.initial_index)
    assert abs(abs(np.vdot(a, b)) - 1) < 1e-10  # equal up to a global phase
    assert gate_counts(opt)["cnot"] < gate_counts(nat)["cnot"]


def test_density_matrix_sampling_is_unbiased():
    qp = qubit_problem(h2(0.735))
    circ = uccsd(2, 1, 1)
    theta = np.array([0.0, 0.0, -0.22])
    dep = DepolarizingEnergy(circ, qp.hamiltonian, 1e-4, 1e-3)
    rho = dep.density_matrix(theta)
    est = ShotNoiseEnergy(circ, qp.hamiltonian, 2000, seed=0)
    x = np.array([est.estimate_from_density_matrix(rho) for _ in range(100)])
    assert abs(x.mean() - dep(theta)) < 4 * x.std() / np.sqrt(len(x))


@pytest.mark.parametrize("builder", [lambda: h2(0.735), lambda: lih(1.6, "sigma")])
def test_tapered_uccsd_reaches_exact(builder):
    p = builder()
    tp = parity_tapered(p)
    circ = taper_circuit(uccsd(p.n_orbitals, p.n_alpha, p.n_beta, "parity"), parity_symmetry_qubits(p), tp.hf_index)
    assert circ.n_qubits == p.n_qubits - 2
    assert run_vqe(circ, tp.hamiltonian).energy == pytest.approx(p.e_cas, abs=1e-7)


def test_h4_is_not_solved_exactly_by_uccsd_when_stretched():
    p = h4_chain(2.0)
    qp = qubit_problem(p)
    assert sector_ground_state(qp)[0] == pytest.approx(p.e_fci, abs=1e-8)
    e = run_vqe(uccsd(4, 2, 2), qp.hamiltonian).energy
    assert e > p.e_fci + 1e-5  # 4 electrons: UCCSD is an approximation
