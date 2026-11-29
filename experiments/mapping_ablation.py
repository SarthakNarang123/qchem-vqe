"""Mapping ablation: Jordan-Wigner vs parity vs Bravyi-Kitaev vs tapered parity.

For each molecule and mapping (all simulated):
* Hamiltonian cost: qubits, Pauli terms, mean/max Pauli weight, QWC groups.
* UCCSD circuit cost: CNOT and 1-qubit gate counts, naive and after the
  peephole pass, at a generic parameter point (counts don't depend on theta).
* For H2 and LiH-6q: the UCCSD-VQE energy (a correctness check: all mappings
  must give the same energy), the energy error under depolarizing noise at the
  optimal parameters (peephole-compiled), and the shot-noise standard deviation
  at 1000 shots per group (200 repetitions, bootstrap 95% CI).

Run:  python experiments/mapping_ablation.py     (~15 min, 1 thread)
"""
import numpy as np
from common import save_json

from qvqe.ansatz import taper_circuit, uccsd
from qvqe.hamiltonian import parity_symmetry_qubits, parity_tapered, qubit_problem
from qvqe.molecule import h2, h4_chain, lih
from qvqe.noise import DepolarizingEnergy, ShotNoiseEnergy, compile_native, gate_counts, peephole, qwc_groups
from qvqe.pauli import popcount
from qvqe.vqe import run_vqe

MOLECULES = {"H2": lambda: h2(0.735), "LiH-6q": lambda: lih(1.6, "sigma"),
             "LiH-10q": lambda: lih(1.6, "full-valence"), "H4": lambda: h4_chain(1.0)}
NOISY = ("H2", "LiH-6q")
P2 = [1e-4, 3e-4, 1e-3, 3e-3]
MAPPINGS = ("jw", "parity", "bk", "parity-tapered")


def build(p, mapping):
    if mapping == "parity-tapered":
        qp = parity_tapered(p)
        circ = taper_circuit(uccsd(p.n_orbitals, p.n_alpha, p.n_beta, "parity"), parity_symmetry_qubits(p), qp.hf_index)
    else:
        qp = qubit_problem(p, mapping)
        circ = uccsd(p.n_orbitals, p.n_alpha, p.n_beta, mapping)
    return qp, circ


def bootstrap_std_ci(x, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    s = [np.std(rng.choice(x, len(x)), ddof=1) for _ in range(n_boot)]
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


if __name__ == "__main__":
    rows = []
    for mol, builder in MOLECULES.items():
        p = builder()
        for mapping in MAPPINGS:
            qp, circ = build(p, mapping)
            weights = [popcount(x | z) for (x, z) in qp.hamiltonian.terms if (x, z) != (0, 0)]
            rot_w = [popcount(op.key[0] | op.key[1]) for op in circ.ops]
            theta = np.full(circ.n_params, 0.3)
            nat = compile_native(circ, theta)
            row = dict(molecule=mol, mapping=mapping, n_qubits=qp.n_qubits, n_terms=len(qp.hamiltonian),
                       mean_weight=float(np.mean(weights)), max_weight=int(max(weights)),
                       qwc_groups=len(qwc_groups(qp.hamiltonian)), n_rotations=len(circ.ops),
                       mean_rotation_weight=float(np.mean(rot_w)),
                       naive=gate_counts(nat), peephole=gate_counts(peephole(nat)))
            if mol in NOISY:
                vqe = run_vqe(circ, qp.hamiltonian)
                row["vqe_error"] = vqe.energy - p.e_cas
                row["depolarizing"] = [
                    dict(p2=p2, error=DepolarizingEnergy(circ, qp.hamiltonian, p2 / 10, p2, optimize=True)(vqe.theta) - p.e_cas)
                    for p2 in P2]
                est = ShotNoiseEnergy(circ, qp.hamiltonian, 1000, seed=1)
                psi = circ.statevector(vqe.theta)
                x = np.array([est.estimate_from_state(psi) for _ in range(200)])
                row["shots_1000"] = dict(std=float(x.std(ddof=1)), std_ci95=bootstrap_std_ci(x),
                                         mean_error=float(x.mean() - p.e_cas), total_shots=est.total_shots)
            rows.append(row)
            print(mol, mapping, row["n_qubits"], row["n_terms"], f"{row['mean_weight']:.2f}", row["naive"],
                  row["peephole"], row.get("depolarizing", "")[:1] if mol in NOISY else "", flush=True)
    save_json("mapping_ablation.json", rows)
