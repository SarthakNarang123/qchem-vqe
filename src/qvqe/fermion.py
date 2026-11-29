"""Fermionic operators and the second-quantized molecular Hamiltonian.

Spin-orbital ordering ("block" ordering, used everywhere in this package)
------------------------------------------------------------------------
With ``m`` spatial orbitals there are ``2m`` spin-orbitals (fermionic modes):

    mode p      = spatial orbital p, spin alpha   (p = 0 .. m-1)
    mode p + m  = spatial orbital p, spin beta

Block ordering is chosen (instead of interleaved alpha/beta) because it makes
the parity-mapping two-qubit reduction trivial: qubit ``m-1`` then stores the
alpha-electron parity and qubit ``2m-1`` the total parity (see ``tapering.py``).

Hamiltonian
-----------
With one-electron integrals ``h[p,q]`` and two-electron integrals in
*chemists'* notation ``eri[p,q,r,s] = (pq|rs)`` over real spatial orbitals,

    H = E_0 + sum_{pq,s} h_pq a+_{ps} a_{qs}
            + 1/2 sum_{pqrs, s t} (pq|rs) a+_{ps} a+_{rt} a_{st} a_{qs}

where ``s, t`` run over spin. ``E_0`` holds nuclear repulsion plus any frozen
core energy. The operator ordering ``a+ a+ a a`` with indices (p, r, s, q)
comes from writing the Coulomb operator 1/r12 between electron 1 (p<-q) and
electron 2 (r<-s).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Tuple

import numpy as np

# A ladder operator is (mode, is_creation). A term is a tuple of ladder ops,
# applied right-to-left like a normal operator product.
Ladder = Tuple[int, bool]
Term = Tuple[Ladder, ...]


@dataclass
class FermionOperator:
    """Sum of products of creation/annihilation operators with coefficients."""

    n_modes: int
    terms: Dict[Term, complex] = field(default_factory=dict)

    def add_term(self, term: Term, coeff: complex) -> None:
        if coeff != 0:
            self.terms[term] = self.terms.get(term, 0.0) + complex(coeff)

    def __add__(self, other: "FermionOperator") -> "FermionOperator":
        out = FermionOperator(self.n_modes, dict(self.terms))
        for t, c in other.terms.items():
            out.add_term(t, c)
        return out

    def __mul__(self, scalar: complex) -> "FermionOperator":
        return FermionOperator(self.n_modes, {t: c * scalar for t, c in self.terms.items()})

    __rmul__ = __mul__

    def __sub__(self, other: "FermionOperator") -> "FermionOperator":
        return self + other * (-1.0)

    def dagger(self) -> "FermionOperator":
        """(c a1 a2 ... ak)^dagger = c* ak^dagger ... a1^dagger."""
        out = FermionOperator(self.n_modes)
        for t, c in self.terms.items():
            out.add_term(tuple((m, not cre) for m, cre in reversed(t)), np.conj(c))
        return out


def number_operator(modes, n_modes: int) -> FermionOperator:
    """Sum of a+_p a_p over the given modes."""
    op = FermionOperator(n_modes)
    for p in modes:
        op.add_term(((p, True), (p, False)), 1.0)
    return op


def molecular_hamiltonian(e0: float, h1: np.ndarray, eri: np.ndarray, tol: float = 1e-12) -> FermionOperator:
    """Build the spin-orbital Hamiltonian (block ordering) from spatial integrals.

    Parameters
    ----------
    e0 : constant energy (nuclear repulsion + frozen-core energy)
    h1 : (m, m) one-electron integrals in the (active) MO basis
    eri : (m, m, m, m) two-electron integrals (pq|rs), chemists' notation
    """
    m = h1.shape[0]
    n = 2 * m
    op = FermionOperator(n)
    op.add_term((), e0)
    spins = (0, m)  # offset for alpha, beta
    for p in range(m):
        for q in range(m):
            if abs(h1[p, q]) > tol:
                for s in spins:
                    op.add_term(((p + s, True), (q + s, False)), h1[p, q])
    for p in range(m):
        for q in range(m):
            for r in range(m):
                for s_ in range(m):
                    v = eri[p, q, r, s_]
                    if abs(v) < tol:
                        continue
                    for a in spins:
                        for b in spins:
                            if p + a == r + b or q + a == s_ + b:
                                continue  # a+_i a+_i = 0 and a_i a_i = 0
                            op.add_term(((p + a, True), (r + b, True), (s_ + b, False), (q + a, False)), 0.5 * v)
    return op


def excitation_generator(occ, vir, n_modes: int) -> FermionOperator:
    """Anti-Hermitian generator T - T^dagger for one (single/double) excitation.

    ``occ`` and ``vir`` are tuples of modes: T = a+_{v1} a+_{v2} ... a_{o2} a_{o1}.
    For a single excitation, occ=(i,), vir=(a,): T = a+_a a_i.
    """
    t = tuple((v, True) for v in vir) + tuple((o, False) for o in reversed(occ))
    op = FermionOperator(n_modes, {t: 1.0})
    return op - op.dagger()
