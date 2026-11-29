"""Molecular integrals and reference energies from PySCF.

PySCF is used only for what a quantum computer would also get from a classical
pre-processing step: the Hartree-Fock orbitals, the integrals in that orbital
basis, and (for validation) exact FCI/CASCI reference energies. Everything
after that (second quantization, qubit mapping, simulation, optimization) is
implemented in this package.

Frozen core / active space
--------------------------
Doubly-occupied core orbitals ``c`` are frozen. Their effect on the active
orbitals is folded into a constant and an effective one-electron operator:

    E_core = E_nuc + sum_c [2 h_cc] + sum_{c,d} [2 (cc|dd) - (cd|dc)]
    h_eff_pq = h_pq + sum_c [2 (pq|cc) - (pc|cq)]

(the factor 2 and the exchange term come from summing the closed-shell core
over both spins).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
from pyscf import ao2mo, fci, gto, mcscf, scf


@dataclass
class MolecularProblem:
    name: str
    bond_length: float
    e_core: float          # nuclear repulsion + frozen-core energy
    h1: np.ndarray         # (m, m) active-space one-electron integrals
    eri: np.ndarray        # (m, m, m, m) active-space (pq|rs)
    n_alpha: int           # active alpha electrons
    n_beta: int
    e_hf: float            # RHF total energy
    e_fci: float           # full FCI (all orbitals, all electrons)
    e_cas: float           # exact energy within the active space (CASCI)

    @property
    def n_orbitals(self) -> int:
        return self.h1.shape[0]

    @property
    def n_qubits(self) -> int:
        return 2 * self.n_orbitals


def diatomic_geometry(a: str, b: str, r: float) -> str:
    return f"{a} 0 0 0; {b} 0 0 {r}"


def build_problem(
    atoms: Sequence[str],
    bond_length: float,
    basis: str = "sto-3g",
    frozen: Sequence[int] = (),
    active: Optional[Sequence[int]] = None,
    name: str = "",
    geometry: Optional[str] = None,
) -> MolecularProblem:
    """Run RHF + FCI for a diatomic (or any ``geometry`` string, in Angstrom)
    and extract active-space integrals.

    ``frozen`` lists doubly-occupied MO indices to freeze; ``active`` lists MO
    indices kept in the active space (default: all non-frozen orbitals).
    """
    if geometry is None:
        geometry = diatomic_geometry(atoms[0], atoms[1], bond_length)
    mol = gto.M(atom=geometry, basis=basis,
                unit="Angstrom", verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-11
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"RHF did not converge at r={bond_length}")
    n_mo = mf.mo_coeff.shape[1]
    e_fci = fci.FCI(mf).kernel()[0]

    if active is None:
        active = [i for i in range(n_mo) if i not in frozen]
    frozen, active = list(frozen), list(active)
    c = mf.mo_coeff
    h_mo = c.T @ mf.get_hcore() @ c
    eri_mo = ao2mo.restore(1, ao2mo.full(mol, c), n_mo)

    e_core = mol.energy_nuc()
    for i in frozen:
        e_core += 2 * h_mo[i, i]
        for j in frozen:
            e_core += 2 * eri_mo[i, i, j, j] - eri_mo[i, j, j, i]
    h_eff = h_mo.copy()
    for i in frozen:
        h_eff += 2 * eri_mo[:, :, i, i] - eri_mo[:, i, i, :]
    h1 = h_eff[np.ix_(active, active)]
    eri = eri_mo[np.ix_(active, active, active, active)]

    n_elec_active = mol.nelectron - 2 * len(frozen)
    n_alpha = n_beta = n_elec_active // 2

    # Exact energy inside the same active space, via PySCF CASCI (independent check)
    cas = mcscf.CASCI(mf, len(active), n_elec_active)
    cas.verbose = 0
    # sort_mo takes 1-based indices; the remaining lowest orbitals become the core,
    # which matches `frozen` as long as frozen orbitals are the lowest ones.
    e_cas = cas.kernel(cas.sort_mo([i + 1 for i in active]))[0]

    return MolecularProblem(name or "".join(atoms), bond_length, float(e_core), h1, eri,
                            n_alpha, n_beta, float(mf.e_tot), float(e_fci), float(e_cas))


def h2(r: float) -> MolecularProblem:
    """H2 / STO-3G: 2 spatial orbitals -> 4 qubits."""
    return build_problem(("H", "H"), r, name="H2")


def lih(r: float, active: str = "full-valence") -> MolecularProblem:
    """LiH / STO-3G with the Li 1s core frozen.

    * ``"full-valence"``: 2 electrons in MOs 1..5 -> 10 qubits.
    * ``"sigma"``: 2 electrons in MOs 1, 2, 5 -> 6 qubits. MOs 3, 4 are the
      Li 2p_x, 2p_y (pi) orbitals; by symmetry they enter only through pi^2
      double excitations, which contribute little correlation.
    * ``"none"``: no frozen core, all 6 MOs -> 12 qubits.
    """
    if active == "full-valence":
        return build_problem(("Li", "H"), r, frozen=[0], name="LiH")
    if active == "sigma":
        return build_problem(("Li", "H"), r, frozen=[0], active=[1, 2, 5], name="LiH")
    if active == "none":
        return build_problem(("Li", "H"), r, name="LiH")
    raise ValueError(active)


def h4_chain(r: float) -> MolecularProblem:
    """Linear H4 / STO-3G with equal spacing r: 4 electrons in 4 orbitals ->
    8 qubits. Stretching the chain makes the electrons strongly correlated,
    the textbook case where single-reference methods (HF, and UCCSD from an HF
    reference) degrade."""
    geom = "; ".join(f"H 0 0 {i * r}" for i in range(4))
    return build_problem(("H", "H"), r, geometry=geom, name="H4")
