"""Optimizer comparison: COBYLA vs L-BFGS-B (parameter-shift) vs SPSA.

Noiseless (exact-expectation) simulations at fixed geometries near
equilibrium. Each (system, ansatz, optimizer) is run from 5 random initial
points. "Evaluations" counts every energy evaluation a quantum computer would
have to run, including 2 per parameterized gate per gradient.

Run:  python experiments/optimizers.py      (~5 min)
"""
import numpy as np
from common import save_json

from qvqe.ansatz import hardware_efficient, uccsd
from qvqe.hamiltonian import qubit_problem
from qvqe.molecule import h2, lih
from qvqe.vqe import run_vqe

SEEDS = range(5)
MAXITER = {"cobyla": 2000, "lbfgsb": 500, "spsa": 1000}


def cases():
    p = h2(0.735)
    qp = qubit_problem(p)
    yield "H2", "UCCSD", p, qp, uccsd(2, 1, 1), 0.1
    yield "H2", "HEA-L2", p, qp, hardware_efficient(4, 2, qp.hf_index), 1.0
    p = lih(1.6, "sigma")
    qp = qubit_problem(p)
    yield "LiH-6q", "UCCSD", p, qp, uccsd(3, 1, 1), 0.1
    yield "LiH-6q", "HEA-L3", p, qp, hardware_efficient(6, 3, qp.hf_index), 1.0


if __name__ == "__main__":
    out = []
    for system, ansatz, p, qp, circ, scale in cases():
        for method in ("cobyla", "lbfgsb", "spsa"):
            for seed in SEEDS:
                theta0 = np.random.default_rng(seed).normal(scale=scale, size=circ.n_params)
                r = run_vqe(circ, qp.hamiltonian, method, theta0, maxiter=MAXITER[method], seed=seed)
                err = r.energy - p.e_cas
                out.append(dict(system=system, ansatz=ansatz, method=method, seed=seed,
                                n_params=circ.n_params, error=err, n_evals=r.n_evals, n_iters=r.n_iters,
                                trace_evals=r.trace_evals, trace_error=list(np.array(r.trace_energy) - p.e_cas)))
                print(f"{system:7s} {ansatz:7s} {method:7s} seed={seed} err={err:.2e} evals={r.n_evals}", flush=True)
    save_json("optimizers.json", out)
