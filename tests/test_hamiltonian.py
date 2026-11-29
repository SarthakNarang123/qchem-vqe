"""Fermion->qubit mappings and molecular Hamiltonians.

Independent checks:
* our Jordan-Wigner / Bravyi-Kitaev Pauli strings vs OpenFermion's,
* ladder operators obey the canonical anticommutation relations,
* sector ground energies vs PySCF FCI / CASCI.
"""
import numpy as np
import pytest

from qvqe.encodings import Encoding, gf2_inverse, bk_matrix
from qvqe.fermion import FermionOperator, molecular_hamiltonian
from qvqe.hamiltonian import parity_tapered, qubit_problem, sector_ground_state
from qvqe.molecule import h2, lih
from qvqe.pauli import PauliSum, key_to_label

openfermion = pytest.importorskip("openfermion")


@pytest.fixture(scope="module")
def h2_problem():
    return h2(0.735)


def to_openfermion(op: FermionOperator):
    out = openfermion.FermionOperator()
    for term, c in op.terms.items():
        out += openfermion.FermionOperator(tuple((m, int(cre)) for m, cre in term), c)
    return out


def from_openfermion(q, n: int) -> PauliSum:
    out = PauliSum(n)
    for term, c in q.terms.items():
        label = ["I"] * n
        for qubit, p in term:
            label[qubit] = p
        out = out + PauliSum.from_label("".join(label), c)
    return out.simplify()


def assert_same(a: PauliSum, b: PauliSum, tol=1e-10):
    diff = (a - b).simplify(tol)
    assert len(diff) == 0, f"differ in {len(diff)} terms, e.g. {list(diff.to_labels().items())[:3]}"


@pytest.mark.parametrize("encoding,of_fn", [("jw", "jordan_wigner"), ("bk", "bravyi_kitaev_tree")])
def test_mapping_matches_openfermion(h2_problem, encoding, of_fn):
    p = h2_problem
    ferm = molecular_hamiltonian(p.e_core, p.h1, p.eri)
    ours = Encoding(encoding, 4).encode(ferm)
    theirs = from_openfermion(getattr(openfermion, of_fn)(to_openfermion(ferm)), 4)
    assert_same(ours, theirs)


@pytest.mark.parametrize("encoding", ["jw", "parity", "bk"])
def test_canonical_anticommutation(encoding):
    n = 5
    enc = Encoding(encoding, n)
    ident = PauliSum.identity(n)
    for i in range(n):
        for j in range(n):
            ai, aj_dag = enc.ladder(i, False), enc.ladder(j, True)
            anti = ai * aj_dag + aj_dag * ai
            assert_same(anti, ident * (1.0 if i == j else 0.0))
            ai2, aj = enc.ladder(i, False), enc.ladder(j, False)
            assert_same(ai2 * aj + aj * ai2, PauliSum(n))


def test_gf2_inverse():
    a = bk_matrix(7)
    assert np.array_equal((a.astype(int) @ gf2_inverse(a)) % 2, np.eye(7, dtype=int))


@pytest.mark.parametrize("encoding", ["jw", "parity", "bk"])
def test_h2_energy_matches_fci(h2_problem, encoding):
    qp = qubit_problem(h2_problem, encoding)
    assert qp.hamiltonian.is_hermitian()
    assert sector_ground_state(qp)[0] == pytest.approx(h2_problem.e_fci, abs=1e-9)
    # HF state energy must equal the RHF energy
    psi = np.zeros(2 ** qp.n_qubits)
    psi[qp.hf_index] = 1.0
    hf = (psi @ qp.hamiltonian.to_sparse() @ psi).real
    assert hf == pytest.approx(h2_problem.e_hf, abs=1e-9)


def test_parity_tapering_keeps_spectrum(h2_problem):
    tp = parity_tapered(h2_problem)
    assert tp.n_qubits == 2
    assert sector_ground_state(tp)[0] == pytest.approx(h2_problem.e_fci, abs=1e-9)


def test_lih_active_space_matches_casci():
    p = lih(1.6, "sigma")
    qp = qubit_problem(p, "jw")
    assert qp.n_qubits == 6
    assert sector_ground_state(qp)[0] == pytest.approx(p.e_cas, abs=1e-8)
    assert p.e_cas >= p.e_fci - 1e-10  # variational: smaller space -> higher energy
