"""Write results/summary.md: the headline tables quoted in the README.

Every number here is computed from results/*.json (no hand-typed values).
    python experiments/summary.py
"""
import collections

import numpy as np
from common import CHEM_ACC, RESULTS, dedupe, load_json

lines = []
w = lines.append

pes = load_json("pes.json")
w("## Potential energy curves (noiseless simulation, STO-3G)\n")
w("| system | qubits | Pauli terms | UCCSD params | max abs(UCCSD − exact) (Ha) | HEA points within 1.6 mHa | "
  "max (exact active − FCI) (mHa) | R_eq FCI (Å) | R_eq UCCSD (Å) | R_eq HF (Å) |")
w("|---|---|---|---|---|---|---|---|---|---|")
for name, d in pes.items():
    R = dedupe(d["rows"])
    eq = d["equilibrium"]
    u = max(abs(x["uccsd"] - x["cas"]) for x in R)
    hea = f"{sum(x['hea'] - x['cas'] < CHEM_ACC for x in R)}/{len(R)}" if "hea" in R[0] else "not run"
    cas_fci = max(x["cas"] - x["fci"] for x in R) * 1e3
    w(f"| {name} | {R[0]['n_qubits']} | {R[0]['n_terms']} | {R[0]['uccsd_params']} | {u:.1e} | {hea} | "
      f"{cas_fci:.2f} | {eq['fci'][0]:.3f} | {eq['uccsd'][0]:.3f} | {eq['hf'][0]:.3f} |")
w("\nR_eq: cubic fit to the 5 grid points nearest the minimum (grid spacing 0.05 Å for H2, 0.1 Å for LiH).\n")

opt = load_json("optimizers.json")
g = collections.defaultdict(list)
for r in opt:
    g[(r["system"], r["ansatz"], r["method"])].append(r)
w("## Optimizer comparison (noiseless, 5 random starts)\n")
w("| system | ansatz | params | optimizer | runs within 1.6 mHa | median error (mHa) | median energy evaluations |")
w("|---|---|---|---|---|---|---|")
for (s, a, m), v in g.items():
    e = np.array([x["error"] for x in v]) * 1e3
    w(f"| {s} | {a} | {v[0]['n_params']} | {m} | {(e < 1.6).sum()}/{len(v)} | {np.median(e):.1e} | "
      f"{int(np.median([x['n_evals'] for x in v]))} |")
w("\nEvaluations include 2 per parameterized gate per parameter-shift gradient (L-BFGS-B) and the SPSA calibration.\n")

noise = load_json("noise.json")
w("## Shot noise at optimal UCCSD parameters (200 repeats)\n")
w("| system | QWC groups | shots per group | total shots | std (mHa) |")
w("|---|---|---|---|---|")
for name, s in noise["shots"].items():
    for r in s["rows"]:
        if r["shots_per_group"] in (100, 1000, 10000, 100000):
            w(f"| {name} | {s['n_groups']} | {r['shots_per_group']} | {r['total_shots']} | {r['std'] * 1e3:.2f} |")
w("\n## SPSA VQE under shot noise (H2, UCCSD, 300 iterations, 5 seeds)\n")
w("| shots per group | median exact error (mHa) | worst (mHa) | runs within 1.6 mHa |")
w("|---|---|---|---|")
by = collections.defaultdict(list)
for r in noise["spsa"]:
    by[r["shots_per_group"]].append(r["error"] * 1e3)
for n, e in by.items():
    e = np.array(e)
    w(f"| {n} | {np.median(e):.2f} | {e.max():.2f} | {(e < 1.6).sum()}/{len(e)} |")
w("\n## Depolarizing noise (p1 = p2/10, exact expectation values)\n")
w("| circuit | CNOTs | p2 | error, no mitigation (mHa) | error, ZNE Richardson (mHa) |")
w("|---|---|---|---|---|")
for name, s in noise["depolarizing"].items():
    for r in s["rows"]:
        if r["p2"] in (1e-4, 1e-3, 1e-2):
            w(f"| {name} | {s['gates']['cnot']} | {r['p2']:.0e} | {r['fixed'] * 1e3:.2f} | {abs(r['zne_richardson']) * 1e3:.1e} |")

(RESULTS / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"wrote {RESULTS / 'summary.md'}")
