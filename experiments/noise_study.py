"""Shot-noise and depolarizing-noise study (all simulated).

A. Shot noise at the optimal UCCSD parameters: bias and standard deviation of
   the QWC-grouped estimator vs shots per group (200 repetitions each).
B. VQE under shot noise: SPSA (noise-robust) optimizing the *sampled* energy;
   the reported error is the exact energy at the final parameters.
C. Depolarizing noise sweep (p2 = CNOT error, p1 = p2/10):
   - energy at the noiseless-optimal parameters,
   - energy after re-optimizing under noise (COBYLA on the noisy energy),
   - zero-noise extrapolation (folding scales 1, 3, 5; linear and Richardson).
   For UCCSD and HEA on H2 (4 qubits) and UCCSD on LiH-6q (evaluation only).

Run:  python experiments/noise_study.py      (~10 min)
"""
import numpy as np
from common import save_json

from qvqe.ansatz import hardware_efficient, uccsd
from qvqe.hamiltonian import qubit_problem
from qvqe.molecule import h2, lih
from qvqe.noise import DepolarizingEnergy, ShotNoiseEnergy, compile_native, gate_counts, zne
from qvqe.vqe import run_vqe

SHOTS = [10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000]
P2 = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2]


def setup():
    p = h2(0.735)
    qp = qubit_problem(p)
    out = {}
    u = uccsd(2, 1, 1)
    out["H2/UCCSD"] = (p, qp, u, run_vqe(u, qp.hamiltonian).theta)
    hea = hardware_efficient(4, 1, qp.hf_index)
    best = min((run_vqe(hea, qp.hamiltonian, "lbfgsb", np.random.default_rng(s).normal(size=hea.n_params))
                for s in range(5)), key=lambda r: r.energy)
    out["H2/HEA-L1"] = (p, qp, hea, best.theta)
    p6 = lih(1.6, "sigma")
    qp6 = qubit_problem(p6)
    u6 = uccsd(3, 1, 1)
    out["LiH-6q/UCCSD"] = (p6, qp6, u6, run_vqe(u6, qp6.hamiltonian).theta)
    return out


def shot_study(cases):
    res = {}
    for name in ("H2/UCCSD", "LiH-6q/UCCSD"):
        p, qp, circ, theta = cases[name]
        rows = []
        for n in SHOTS:
            est = ShotNoiseEnergy(circ, qp.hamiltonian, n, seed=n)
            psi = circ.statevector(theta)
            x = np.array([est.estimate_from_state(psi) for _ in range(200)])
            rows.append(dict(shots_per_group=n, total_shots=est.total_shots, mean_error=x.mean() - p.e_cas,
                             std=x.std(ddof=1)))
            print(f"shots {name} n={n} std={x.std():.2e}", flush=True)
        res[name] = dict(n_groups=len(est.groups), n_terms=len(qp.hamiltonian), rows=rows)
    return res


def spsa_under_shots(cases):
    p, qp, circ, _ = cases["H2/UCCSD"]
    rows = []
    for n in (100, 1000, 10000):
        for seed in range(5):
            est = ShotNoiseEnergy(circ, qp.hamiltonian, n, seed=seed)
            r = run_vqe(circ, qp.hamiltonian, "spsa", np.zeros(3), maxiter=300, objective=est, seed=seed)
            rows.append(dict(shots_per_group=n, seed=seed, error=r.energy - p.e_cas,
                             total_shots=r.n_evals * est.total_shots,
                             trace_evals=r.trace_evals, trace_error=list(np.array(r.trace_energy) - p.e_cas)))
            print(f"spsa shots={n} seed={seed} err={r.energy - p.e_cas:.2e}", flush=True)
    return rows


def depolarizing_study(cases):
    res = {}
    for name, (p, qp, circ, theta) in cases.items():
        rows = []
        for p2 in P2:
            p1 = p2 / 10
            fixed = [DepolarizingEnergy(circ, qp.hamiltonian, p1, p2, s)(theta) for s in (1, 3, 5)]
            row = dict(p2=p2, p1=p1, fixed=fixed[0] - p.e_cas,
                       zne_linear=zne(fixed[:2], (1, 3), 1) - p.e_cas,
                       zne_richardson=zne(fixed, (1, 3, 5), 2) - p.e_cas)
            if name.startswith("H2"):  # re-optimize under noise (cheap at 4 qubits)
                noisy = DepolarizingEnergy(circ, qp.hamiltonian, p1, p2)
                r = run_vqe(circ, qp.hamiltonian, "cobyla", theta, maxiter=600, objective=noisy)
                row.update(reopt_noisy=noisy(r.theta) - p.e_cas, reopt_exact=r.energy - p.e_cas)
            rows.append(row)
            print(f"depol {name} p2={p2:.0e} fixed={row['fixed']:.2e} rich={row['zne_richardson']:.2e}", flush=True)
        res[name] = dict(gates=gate_counts(compile_native(circ, theta)), n_params=circ.n_params, rows=rows)
    return res


if __name__ == "__main__":
    cases = setup()
    save_json("noise.json", dict(shots=shot_study(cases), spsa=spsa_under_shots(cases),
                                 depolarizing=depolarizing_study(cases)))
