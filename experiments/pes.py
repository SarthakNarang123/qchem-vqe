"""Potential energy curves for H2 and LiH (STO-3G), all simulated (noiseless).

For each bond length we record: RHF, FCI (PySCF), exact energy in the active
space (CASCI = sector diagonalization of our qubit Hamiltonian), and VQE with
UCCSD and the hardware-efficient ansatz (HEA), both optimized with L-BFGS-B
using parameter-shift gradients. HEA uses several random restarts (it has
many local minima); we keep the best and also store all restarts.

Run:  python experiments/pes.py [SYSTEM ...]   (~75 min total on a laptop CPU)
Results for each system are merged into results/pes.json.
"""
import time

import numpy as np
from common import save_json

from qvqe.ansatz import hardware_efficient, uccsd
from qvqe.hamiltonian import qubit_problem, sector_ground_state
from qvqe.molecule import h2, lih
from qvqe.vqe import run_vqe

SYSTEMS = {
    # name: (builder, bond lengths in Angstrom, HEA layers or None)
    "H2": (h2, np.round(np.concatenate([np.arange(0.30, 1.0, 0.05), np.arange(1.0, 3.01, 0.2)]), 3), 2),
    "LiH-6q": (lambda r: lih(r, "sigma"), np.unique(np.round(np.concatenate([np.arange(0.9, 2.2, 0.1), np.arange(2.2, 4.01, 0.3)]), 3)), 3),
    "LiH-10q": (lambda r: lih(r, "full-valence"), np.unique(np.round(np.concatenate([np.arange(0.9, 2.2, 0.1), np.arange(2.2, 4.01, 0.3)]), 3)), None),
}
# Random restarts for the HEA. LiH-6q has 48 HEA parameters and each restart
# costs ~1-2 min there, so it gets fewer restarts than H2.
HEA_RESTARTS = {"H2": 4, "LiH-6q": 2}


def run_system(name):
    build, radii, hea_layers = SYSTEMS[name]
    rows = []
    for r in radii:
        t0 = time.time()
        p = build(float(r))
        qp = qubit_problem(p, "jw")
        e_exact, _ = sector_ground_state(qp)
        circ = uccsd(p.n_orbitals, p.n_alpha, p.n_beta)
        u = run_vqe(circ, qp.hamiltonian, "lbfgsb")
        row = dict(r=float(r), hf=p.e_hf, fci=p.e_fci, cas=p.e_cas, exact_qubit=e_exact,
                   uccsd=u.energy, uccsd_evals=u.n_evals, uccsd_iters=u.n_iters,
                   n_qubits=qp.n_qubits, n_terms=len(qp.hamiltonian), uccsd_params=circ.n_params)
        if hea_layers:
            hea = hardware_efficient(qp.n_qubits, hea_layers, qp.hf_index)
            rng = np.random.default_rng(int(r * 1000))
            runs = [run_vqe(hea, qp.hamiltonian, "lbfgsb", rng.uniform(-np.pi, np.pi, hea.n_params) * 0.3)
                    for _ in range(HEA_RESTARTS[name])]
            row.update(hea=min(x.energy for x in runs), hea_all=[x.energy for x in runs],
                       hea_params=hea.n_params, hea_evals=sum(x.n_evals for x in runs))
        rows.append(row)
        print(f"{name} r={r:.2f} hf={p.e_hf:.6f} cas={p.e_cas:.6f} "
              f"dU={1e3*(u.energy-p.e_cas):.2e}mHa"
              + (f" dHEA={1e3*(row['hea']-p.e_cas):.3f}mHa" if hea_layers else "")
              + f" ({time.time()-t0:.1f}s)", flush=True)
    return rows


def equilibrium(r, e):
    """Bond length of the minimum: cubic fit to the 5 grid points nearest the
    grid minimum, minimized on a fine grid."""
    r, e = np.asarray(r), np.asarray(e)
    i = int(np.argmin(e))
    sl = slice(max(i - 2, 0), min(i + 3, len(r)))
    c = np.polyfit(r[sl], e[sl], 3)
    fine = np.linspace(r[sl][0], r[sl][-1], 4001)
    j = int(np.argmin(np.polyval(c, fine)))
    return float(fine[j]), float(np.polyval(c, fine[j]))


if __name__ == "__main__":
    import sys
    from common import RESULTS, load_json
    out = load_json("pes.json") if (RESULTS / "pes.json").exists() else {}
    for name in sys.argv[1:] or SYSTEMS:
        rows = run_system(name)
        r = [x["r"] for x in rows]
        eq = {m: equilibrium(r, [x[m] for x in rows]) for m in ("hf", "fci", "cas", "uccsd", "hea") if m in rows[0]}
        out[name] = dict(rows=rows, equilibrium=eq)
        save_json("pes.json", out)
