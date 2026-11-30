"""Ansatz ablations (noiseless simulation).

A. H4 linear chain (4 electrons, 8 qubits): UCCSD is no longer exact. PES with
   two excitation orderings (doubles-first, singles-first); each is the best
   of a zero start and one random start, so ordering effects can be told apart
   from local minima.
B. HEA depth: L = 1..4 layers on H2 and LiH-6q, 5 random starts each
   (L-BFGS-B, at most 300 iterations): error distribution vs depth.
C. Warm-started HEA PES for LiH-6q (L = 3): optimize at 1.6 A (best of 3
   starts), then walk outward in both directions, starting each bond length
   from the previous solution. Phase 1 used independent cold restarts.

Run:  python experiments/ansatz_ablation.py [h4|depth|warm]   (~1.5 h total, 1 thread)
"""
import sys

import numpy as np
from common import save_json, RESULTS, load_json

from qvqe.ansatz import hardware_efficient, uccsd
from qvqe.hamiltonian import qubit_problem
from qvqe.molecule import h2, h4_chain, lih
from qvqe.vqe import run_vqe


def h4_pes():
    rows = []
    for r in np.round(np.arange(0.6, 2.61, 0.2), 2):
        p = h4_chain(float(r))
        qp = qubit_problem(p)
        row = dict(r=float(r), hf=p.e_hf, fci=p.e_fci)
        for order in ("doubles-first", "singles-first"):
            circ = uccsd(4, 2, 2, order=order)
            starts = [np.zeros(circ.n_params), np.random.default_rng(int(r * 100)).normal(scale=0.1, size=circ.n_params)]
            runs = [run_vqe(circ, qp.hamiltonian, "lbfgsb", t0) for t0 in starts]
            row[order] = min(x.energy for x in runs)
            row[order + "_starts"] = [x.energy for x in runs]
        rows.append(row)
        print("h4", r, {k: round((row[k] - p.e_fci) * 1e3, 3) for k in ("hf", "doubles-first", "singles-first")}, flush=True)
    return rows


def hea_depth():
    rows = []
    for name, p in (("H2", h2(0.735)), ("LiH-6q", lih(1.6, "sigma"))):
        qp = qubit_problem(p)
        for layers in (1, 2, 3, 4):
            circ = hardware_efficient(qp.n_qubits, layers, qp.hf_index)
            for seed in range(5):
                t0 = np.random.default_rng(seed).uniform(-np.pi, np.pi, circ.n_params) * 0.3
                r = run_vqe(circ, qp.hamiltonian, "lbfgsb", t0, maxiter=300)
                rows.append(dict(system=name, layers=layers, seed=seed, n_params=circ.n_params,
                                 error=r.energy - p.e_cas, n_evals=r.n_evals))
                print("depth", name, layers, seed, f"{(r.energy - p.e_cas) * 1e3:.3f} mHa", flush=True)
    return rows


def hea_warm():
    radii = np.unique(np.round(np.concatenate([np.arange(0.9, 2.2, 0.1), np.arange(2.2, 4.01, 0.3)]), 3))
    start = int(np.argmin(abs(radii - 1.6)))
    order = list(range(start, len(radii))) + list(range(start - 1, -1, -1))
    res = {}
    theta_eq = None
    for i in order:
        r = float(radii[i])
        p = lih(r, "sigma")
        qp = qubit_problem(p)
        circ = hardware_efficient(6, 3, qp.hf_index)
        if theta_eq is None:  # first point: best of 3 cold starts
            runs = [run_vqe(circ, qp.hamiltonian, "lbfgsb", np.random.default_rng(s).uniform(-np.pi, np.pi, circ.n_params) * 0.3)
                    for s in range(3)]
            best = min(runs, key=lambda x: x.energy)
            theta_eq = best.theta
        else:
            # continue from the neighbour on the side we came from
            prev = i - 1 if i > start else i + 1
            best = run_vqe(circ, qp.hamiltonian, "lbfgsb", res[prev]["theta"])
        res[i] = dict(r=r, cas=p.e_cas, hea=best.energy, theta=best.theta, n_evals=best.n_evals)
        print("warm", r, f"{(best.energy - p.e_cas) * 1e3:.3f} mHa", flush=True)
    return [{k: v for k, v in res[i].items() if k != "theta"} for i in range(len(radii))]


if __name__ == "__main__":
    # h4 and depth go to ansatz_ablation.json; warm goes to its own file so that
    # two parts can run in parallel processes without overwriting each other.
    parts = sys.argv[1:] or ["h4", "depth", "warm"]
    for part in parts:
        result = {"h4": h4_pes, "depth": hea_depth, "warm": hea_warm}[part]()
        name = "ansatz_warm.json" if part == "warm" else "ansatz_ablation.json"
        out = load_json(name) if (RESULTS / name).exists() else {}  # re-read just before writing
        out[part] = result
        save_json(name, out)
