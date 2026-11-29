"""Phase-2 noise experiments with error bars (all simulated).

A. ZNE under shot noise. H2 / UCCSD (JW, peephole-compiled), p2 = 1e-3,
   p1 = 1e-4. Density matrices at folding scales 1, 3, 5 are computed once;
   each repetition samples all three with `shots` per QWC group and
   extrapolates. 200 repetitions -> mean error and its spread. Shows that ZNE
   removes bias but amplifies variance.
B. SPSA-VQE under shot noise with 20 seeds (phase 1 had 5): median and
   interquartile range of the exact energy error at the final parameters.

Run:  python experiments/noise_phase2.py     (~15 min, 1 thread)
"""
import numpy as np
from common import save_json

from qvqe.ansatz import uccsd
from qvqe.hamiltonian import qubit_problem
from qvqe.molecule import h2
from qvqe.noise import DepolarizingEnergy, ShotNoiseEnergy, zne
from qvqe.vqe import run_vqe

SCALES = (1, 3, 5)


def zne_with_shots(p, qp, circ, theta, p2=1e-3, reps=200):
    rhos = [DepolarizingEnergy(circ, qp.hamiltonian, p2 / 10, p2, s, optimize=True).density_matrix(theta)
            for s in SCALES]
    exact_scaled = [float((qp.hamiltonian.to_sparse() @ r).trace().real) for r in rhos]
    out = dict(p2=p2, exact_scaled=[e - p.e_cas for e in exact_scaled], rows=[])
    for shots in (1000, 10000, 100000):
        est = ShotNoiseEnergy(circ, qp.hamiltonian, shots, seed=shots)
        raw, lin, rich = [], [], []
        for _ in range(reps):
            e = [est.estimate_from_density_matrix(r) for r in rhos]
            raw.append(e[0])
            lin.append(zne(e[:2], SCALES[:2], 1))
            rich.append(zne(e, SCALES, 2))
        row = dict(shots_per_group=shots, total_shots_per_scale=est.total_shots)
        for name, x in (("unmitigated", raw), ("zne_linear", lin), ("zne_richardson", rich)):
            x = np.array(x) - p.e_cas
            row[name] = dict(mean=float(x.mean()), std=float(x.std(ddof=1)),
                             sem=float(x.std(ddof=1) / np.sqrt(reps)), rmse=float(np.sqrt((x ** 2).mean())))
        out["rows"].append(row)
        print("zne", shots, {k: round(row[k]["mean"] * 1e3, 3) for k in ("unmitigated", "zne_linear", "zne_richardson")},
              {k: round(row[k]["std"] * 1e3, 3) for k in ("unmitigated", "zne_linear", "zne_richardson")}, flush=True)
    return out


def spsa_seeds(p, qp, circ, seeds=20):
    rows = []
    for shots in (100, 1000, 10000):
        errs = []
        for seed in range(seeds):
            est = ShotNoiseEnergy(circ, qp.hamiltonian, shots, seed=1000 + seed)
            r = run_vqe(circ, qp.hamiltonian, "spsa", np.zeros(circ.n_params), maxiter=300, objective=est, seed=seed)
            errs.append(r.energy - p.e_cas)
        e = np.array(errs)
        rows.append(dict(shots_per_group=shots, errors=e, median=float(np.median(e)),
                         q25=float(np.percentile(e, 25)), q75=float(np.percentile(e, 75)),
                         frac_chem_acc=float((e < 1.6e-3).mean())))
        print("spsa", shots, f"median {np.median(e)*1e3:.3f} mHa, within 1.6 mHa: {(e < 1.6e-3).mean():.2f}", flush=True)
    return rows


if __name__ == "__main__":
    p = h2(0.735)
    qp = qubit_problem(p)
    circ = uccsd(2, 1, 1)
    theta = run_vqe(circ, qp.hamiltonian).theta
    save_json("noise_phase2.json", dict(zne_shots=zne_with_shots(p, qp, circ, theta), spsa_seeds=spsa_seeds(p, qp, circ)))
