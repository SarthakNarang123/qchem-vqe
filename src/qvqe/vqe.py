"""Energy evaluation, parameter-shift gradients, and the optimizers.

Parameter-shift rule
--------------------
For a single gate exp(-i phi/2 P) with P^2 = I, the energy is a sinusoid in
phi: E(phi) = a + b cos(phi) + c sin(phi). Hence, exactly (not approximately),

    dE/dphi = [E(phi + pi/2) - E(phi - pi/2)] / 2.

If parameter theta_k appears in several gates g with phi_g = coeff_g theta_k
(e.g. the 8 Pauli rotations of one UCCSD double excitation), the chain rule
gives

    dE/dtheta_k = sum_g coeff_g [E(phi_g + pi/2) - E(phi_g - pi/2)] / 2,

shifting one gate at a time. On hardware each E(.) is a separate circuit
execution, so a gradient costs 2 x (#parameterized gates) energy evaluations;
we count it that way.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional

import numpy as np
from scipy.optimize import minimize

from .circuit import Circuit, PauliRotation
from .pauli import PauliSum


class EnergyFunction:
    """Exact (noiseless, infinite-shot) energy <psi(theta)|H|psi(theta)>."""

    def __init__(self, circuit: Circuit, hamiltonian: PauliSum):
        self.circuit = circuit
        self.H = hamiltonian.to_sparse()

    def energy_of_state(self, psi: np.ndarray) -> float:
        return float(np.vdot(psi, self.H @ psi).real)

    def __call__(self, theta) -> float:
        return self.energy_of_state(self.circuit.statevector(theta))


def parameter_shift_gradient(f: EnergyFunction, theta) -> np.ndarray:
    """Exact gradient via the shift rule. Prefix states are cached so each
    shifted circuit only re-simulates from the shifted gate onwards (a pure
    simulation speed-up; the evaluation count is unchanged)."""
    circ = f.circuit
    theta = np.asarray(theta, dtype=float)
    prefix = [circ.initial_state()]
    for op in circ.ops:
        prefix.append(circ.apply_op(op, prefix[-1], theta))
    grad = np.zeros(circ.n_params)
    for i in circ.parameterized_ops():
        op: PauliRotation = circ.ops[i]
        vals = []
        for delta in (np.pi / 2, -np.pi / 2):
            psi = circ.apply_op(op, prefix[i], theta, delta)
            for later in circ.ops[i + 1:]:
                psi = circ.apply_op(later, psi, theta)
            vals.append(f.energy_of_state(psi))
        grad[op.param] += op.coeff * (vals[0] - vals[1]) / 2
    return grad


def finite_difference_gradient(f: Callable, theta, h: float = 1e-6) -> np.ndarray:
    theta = np.asarray(theta, dtype=float)
    g = np.zeros_like(theta)
    for k in range(len(theta)):
        e = np.zeros_like(theta)
        e[k] = h
        g[k] = (f(theta + e) - f(theta - e)) / (2 * h)
    return g


@dataclass
class VQEResult:
    method: str
    energy: float                       # exact energy at the final parameters
    theta: np.ndarray
    n_evals: int                        # energy evaluations (incl. gradient cost)
    n_iters: int
    trace_evals: List[int] = field(default_factory=list)
    trace_energy: List[float] = field(default_factory=list)


def run_vqe(
    circuit: Circuit,
    hamiltonian: PauliSum,
    method: str = "lbfgsb",
    theta0: Optional[np.ndarray] = None,
    maxiter: int = 500,
    objective: Optional[Callable] = None,
    seed: int = 0,
    spsa_kwargs: Optional[dict] = None,
) -> VQEResult:
    """Minimize the energy with COBYLA, L-BFGS-B (+ parameter-shift), or SPSA.

    ``objective`` optionally replaces the exact energy with a noisy estimator
    (shot noise / depolarizing). The *trace* always records the exact energy
    at each iterate - that is a simulator-only diagnostic and is not counted.
    """
    exact = EnergyFunction(circuit, hamiltonian)
    obj = objective if objective is not None else exact
    n_rot = len(circuit.parameterized_ops())
    theta0 = np.zeros(circuit.n_params) if theta0 is None else np.asarray(theta0, float)
    count = {"evals": 0}
    trace_e, trace_n = [], []

    def f(x):
        count["evals"] += 1
        return obj(x)

    def record(x):
        trace_n.append(count["evals"])
        trace_e.append(exact(x))

    record(theta0)
    if method == "cobyla":
        res = minimize(f, theta0, method="COBYLA", callback=record,
                       options={"maxiter": maxiter, "rhobeg": 0.3, "tol": 1e-8})
        theta, iters = res.x, len(trace_e) - 1
    elif method == "lbfgsb":
        def jac(x):
            count["evals"] += 2 * n_rot
            return parameter_shift_gradient(exact, x)
        res = minimize(f, theta0, jac=jac, method="L-BFGS-B", callback=record,
                       options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-7})
        theta, iters = res.x, res.nit
    elif method == "spsa":
        theta, iters = spsa(f, theta0, maxiter, seed=seed, callback=record, **(spsa_kwargs or {}))
    else:
        raise ValueError(method)
    return VQEResult(method, exact(theta), np.asarray(theta), count["evals"], iters, trace_n, trace_e)


def spsa(f, theta0, maxiter, seed=0, callback=None, alpha=0.602, gamma=0.101,
         c=0.1, target_step=0.1, calib_samples=10):
    """Simultaneous Perturbation Stochastic Approximation (Spall 1998).

    Each iteration perturbs ALL parameters at once along a random +/-1 vector
    Delta and estimates the gradient from just two evaluations:

        g_k = [f(x + c_k Delta) - f(x - c_k Delta)] / (2 c_k) * Delta

    with gains a_k = a / (k + 1 + A)^alpha, c_k = c / (k + 1)^gamma. The scale
    ``a`` is calibrated so the first step has size ~``target_step`` (the same
    heuristic Qiskit uses). Cost: 2 evaluations per iteration, independent of
    the number of parameters, and robust to noise in f.
    """
    rng = np.random.default_rng(seed)
    x = np.array(theta0, dtype=float)
    A = 0.1 * maxiter
    mags = []
    for _ in range(calib_samples):
        d = rng.choice([-1.0, 1.0], size=x.size)
        mags.append(abs(f(x + c * d) - f(x - c * d)) / (2 * c))
    a = target_step * (A + 1) ** alpha / max(np.mean(mags), 1e-8)
    for k in range(maxiter):
        ak, ck = a / (k + 1 + A) ** alpha, c / (k + 1) ** gamma
        d = rng.choice([-1.0, 1.0], size=x.size)
        g = (f(x + ck * d) - f(x - ck * d)) / (2 * ck) * d
        x = x - ak * g
        if callback is not None:
            callback(x)
    return x, maxiter
