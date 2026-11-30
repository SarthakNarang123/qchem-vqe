"""Generate report/numbers.typ: every number and table quoted in the report.

Reads only results/*.json, so the report cannot drift from the experiments.
    python report/make_numbers.py
"""
import collections
import json
import pathlib
import re

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
R = ROOT / "results"
CHEM = 1.6e-3
out = ['#import "../../_templates/report.typ": result-table', ""]


def load(name):
    p = R / name
    return json.loads(p.read_text()) if p.exists() else None


def dedupe(rows, key="r"):
    """Unique bond lengths only (see experiments/common.py: dedupe)."""
    seen, out = set(), []
    for x in rows:
        if x[key] not in seen:
            seen.add(x[key])
            out.append(x)
    return out


def let(name, value):
    out.append(f"#let {name} = [{value}]")


def num(x, f):
    return format(x, f).replace("-", "−")


def sci(x, digits=1):
    """1.2e-05 -> 1.2 × 10^(−5) as Typst math."""
    m, e = f"{x:.{digits}e}".split("e")
    return f"${m} times 10^({int(e)})$".replace("-", "−")


def table(name, columns, header, rows, left=1):
    """A result-table set in 9 pt; the first ``left`` columns are left-aligned."""
    hdr = ", ".join(f"[{h}]" for h in header)
    body = "".join("  " + ", ".join(f"[{c}]" for c in r) + ",\n" for r in rows)
    align = "(" + ", ".join(["left"] * left + ["right"] * (columns - left)) + ",)"
    out.append(f"#let {name} = {{ set text(9pt); result-table(columns: {columns}, align: {align},\n"
               f"  header: ({hdr}),\n{body}) }}")


# ------------------------------------------------------------------ tests
import subprocess
import sys

collected = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q"], cwd=ROOT,
                           capture_output=True, text=True).stdout
let("n-tests", re.search(r"(\d+) tests? collected", collected).group(1))

# ------------------------------------------------------------------ PES
pes = load("pes.json")
for _d in pes.values():
    _d["rows"] = dedupe(_d["rows"])
rows = []
for name, d in pes.items():
    P, eq = d["rows"], d["equilibrium"]
    hf_err = [(x["hf"] - x["fci"]) * 1e3 for x in P]
    rows.append([name, P[0]["n_qubits"], P[0]["n_terms"], P[0]["uccsd_params"], len(P),
                 sci(max(abs(x["uccsd"] - x["cas"]) for x in P)),
                 f"{sum(x['hea'] - x['cas'] < CHEM for x in P)}/{len(P)}" if "hea" in P[0] else "—",
                 num(max(x["cas"] - x["fci"] for x in P) * 1e3, ".2f"),
                 f"{num(min(hf_err), '.1f')}–{num(max(hf_err), '.1f')}"])
table("pes-table", 9, ["System", "Qubits", "Terms", "UCCSD params", "Points", "max UCCSD error (Ha)",
                       "HEA < 1.6 mHa", "active − FCI max (mHa)", "HF error (mHa)"], rows)
eqrows = []
for name, d in pes.items():
    eq = d["equilibrium"]
    eqrows.append([name] + [num(eq[m][0], ".3f") if m in eq else "—" for m in ("fci", "cas", "uccsd", "hea", "hf")]
                  + [num((eq["hf"][1] - eq["fci"][1]) * 1e3, ".1f")])
table("eq-table", 7, ["System", "FCI", "exact (active)", "UCCSD-VQE", "HEA-VQE", "HF", 'HF − FCI at min (mHa)'], eqrows)
let("uccsd-max-err-all", sci(max(abs(x["uccsd"] - x["cas"]) for d in pes.values() for x in d["rows"])))
h2r, lir = pes["H2"]["rows"], pes["LiH-6q"]["rows"]
let("hea-h2-ok", f"{sum(x['hea'] - x['cas'] < CHEM for x in h2r)}/{len(h2r)}")
let("hea-lih-ok", f"{sum(x['hea'] - x['cas'] < CHEM for x in lir)}/{len(lir)}")
let("h2-hf-err-eq", num((pes["H2"]["equilibrium"]["hf"][1] - pes["H2"]["equilibrium"]["fci"][1]) * 1e3, ".1f"))
let("h2-hf-err-max", num((h2r[-1]["hf"] - h2r[-1]["fci"]) * 1e3, ".0f"))
let("h2-rmax", num(h2r[-1]["r"], ".1f"))
let("h2-req", num(pes["H2"]["equilibrium"]["fci"][0], ".3f"))
let("h2-req-hf", num(pes["H2"]["equilibrium"]["hf"][0], ".3f"))
let("lih-req", num(pes["LiH-10q"]["equilibrium"]["fci"][0], ".3f"))
let("lih-req-hf", num(pes["LiH-10q"]["equilibrium"]["hf"][0], ".3f"))
let("lih6-req-uccsd", num(pes["LiH-6q"]["equilibrium"]["uccsd"][0], ".3f"))
let("lih6-cas-max", num(max(x["cas"] - x["fci"] for x in lir) * 1e3, ".2f"))
let("lih10-cas-max", num(max(x["cas"] - x["fci"] for x in pes["LiH-10q"]["rows"]) * 1e3, ".2f"))
let("h2-de", num((h2r[-1]["fci"] - pes["H2"]["equilibrium"]["fci"][1]) * 1e3, ".0f"))
let("lih-de", num((pes["LiH-10q"]["rows"][-1]["fci"] - pes["LiH-10q"]["equilibrium"]["fci"][1]) * 1e3, ".0f"))
let("lih-hf-err-max", num((lir[-1]["hf"] - lir[-1]["fci"]) * 1e3, ".0f"))

# ------------------------------------------------------------------ optimizers
opt = load("optimizers.json")
g = collections.defaultdict(list)
for r in opt:
    g[(r["system"], r["ansatz"], r["method"])].append(r)
mname = {"cobyla": "COBYLA", "lbfgsb": "L-BFGS-B", "spsa": "SPSA"}
orows = []
for (s, a, m), v in g.items():
    e = np.array([x["error"] for x in v]) * 1e3
    orows.append([s, a, v[0]["n_params"], mname[m], f"{(e < 1.6).sum()}/{len(v)}", sci(np.median(e)),
                  sci(e.max()), int(np.median([x["n_evals"] for x in v])), int(np.median([x["n_iters"] for x in v]))])
table("opt-table", 9, ["System", "Ansatz", "Params", "Optimizer", "< 1.6 mHa", "median err (mHa)", "worst (mHa)",
                       "median evals", "median iters"], orows, left=2)

# ------------------------------------------------------------------ phase-1 noise
noise = load("noise.json")
srows = []
for name, s in noise["shots"].items():
    for r in s["rows"]:
        srows.append([name, s["n_groups"], r["shots_per_group"], r["total_shots"], num(r["std"] * 1e3, ".2f"),
                      num(r["mean_error"] * 1e3, "+.2f")])
table("shot-table", 6, ["Circuit", "QWC groups", "Shots/group", "Total shots", "std (mHa)", "mean err (mHa)"], srows)
s100 = next(r for r in noise["shots"]["H2/UCCSD"]["rows"] if r["shots_per_group"] == 100)
let("shot-std-100", num(s100["std"] * 1e3, ".0f"))


def shots_for(name):
    rows = noise["shots"][name]["rows"]
    return next(r["total_shots"] for r in rows if r["std"] < CHEM)


let("shots-chem-h2", f"{shots_for('H2/UCCSD'):,}".replace(",", " "))
let("shots-chem-lih", f"{shots_for('LiH-6q/UCCSD'):,}".replace(",", " "))
drows = []
for name, s in noise["depolarizing"].items():
    for r in s["rows"]:
        if r["p2"] == 0:
            continue
        drows.append([name, s["gates"]["cnot"], num(r["p2"], ".0e"), num(r["fixed"] * 1e3, ".2f"),
                      num(r["reopt_noisy"] * 1e3, ".2f") if "reopt_noisy" in r else "—",
                      num(abs(r["zne_linear"]) * 1e3, ".3f"), num(abs(r["zne_richardson"]) * 1e3, ".3f")])
table("depol-table", 7, ["Circuit", "CNOTs", "$p_2$", "no mitigation", "re-optimized", "ZNE linear", "ZNE Richardson"], drows)
dl = {r["p2"]: r for r in noise["depolarizing"]["LiH-6q/UCCSD"]["rows"]}
let("lih-jw-cnot-naive", noise["depolarizing"]["LiH-6q/UCCSD"]["gates"]["cnot"])
let("lih-rich-1e3", num(abs(dl[1e-3]["zne_richardson"]) * 1e3, ".1f"))
dh = {r["p2"]: r for r in noise["depolarizing"]["H2/UCCSD"]["rows"]}
let("h2-err-1e4", num(dh[1e-4]["fixed"] * 1e3, ".1f"))
let("h2-err-1e3", num(dh[1e-3]["fixed"] * 1e3, ".0f"))
let("lih-err-1e3", num(dl[1e-3]["fixed"] * 1e3, ".0f"))
let("h2-rich-1e3", num(abs(dh[1e-3]["zne_richardson"]) * 1e3, ".2f"))
let("reopt-max-shift", num(max(r["reopt_exact"] for r in noise["depolarizing"]["H2/UCCSD"]["rows"] if r["p2"] <= 3e-3) * 1e3, ".2f"))

# ------------------------------------------------------------------ mapping ablation
mp = load("mapping_ablation.json")
ML = {"jw": "JW", "parity": "parity", "bk": "BK", "parity-tapered": "tapered"}
table("map-table", 9, ["Molecule", "Mapping", "Qubits", "Terms", "weight mean / max", "QWC groups", "rot. weight",
                       "CNOT naive", "CNOT peephole"],
      [[r["molecule"], ML[r["mapping"]], r["n_qubits"], r["n_terms"], f"{num(r['mean_weight'], '.2f')} / {r['max_weight']}",
        r["qwc_groups"], num(r["mean_rotation_weight"], ".2f"), r["naive"]["cnot"], r["peephole"]["cnot"]] for r in mp], left=2)
nrows = []
for r in mp:
    if "depolarizing" not in r:
        continue
    d = {x["p2"]: x["error"] for x in r["depolarizing"]}
    s = r["shots_1000"]
    nrows.append([r["molecule"], ML[r["mapping"]], r["peephole"]["cnot"], num(d[1e-4] * 1e3, ".2f"), num(d[1e-3] * 1e3, ".1f"),
                  s["total_shots"], f"{num(s['std'] * 1e3, '.2f')} [{num(s['std_ci95'][0] * 1e3, '.2f')}, {num(s['std_ci95'][1] * 1e3, '.2f')}]",
                  num(s["std"] * 1e3 * np.sqrt(s["total_shots"]), ".0f")])
table("map-noise-table", 8, ["Molecule", "Mapping", "CNOTs", "err, $p_2 = 10^(-4)$", "err, $p_2 = 10^(-3)$",
                             "total shots", "std [95% CI]", "$sigma sqrt(T)$"], nrows, left=2)
let("map-vqe-max", sci(max(abs(r["vqe_error"]) for r in mp if "vqe_error" in r)))
eff = lambda mol, m: (lambda s: s["std"] * 1e3 * np.sqrt(s["total_shots"]))(next(r for r in mp if r["molecule"] == mol and r["mapping"] == m)["shots_1000"])
let("h2-shot-ratio", num((eff("H2", "jw") / eff("H2", "parity")) ** 2, ".1f"))
let("lih-shot-ratio-bk", num((eff("LiH-6q", "bk") / eff("LiH-6q", "jw")) ** 2, ".1f"))
pick = lambda mol, m: next(r for r in mp if r["molecule"] == mol and r["mapping"] == m)
jw, tp = pick("H2", "jw"), pick("H2", "parity-tapered")
let("jw-h2-cnot", jw["peephole"]["cnot"])
let("taper-h2-cnot", tp["peephole"]["cnot"])
err = lambda r, p: next(x["error"] for x in r["depolarizing"] if x["p2"] == p)
let("taper-h2-gain", num(err(jw, 1e-3) / err(tp, 1e-3), ".1f"))
lj, lt, lb = pick("LiH-6q", "jw"), pick("LiH-6q", "parity-tapered"), pick("LiH-6q", "bk")
let("taper-lih-gain", num(100 * (1 - err(lt, 1e-3) / err(lj, 1e-3)), ".0f"))
let("bk-lih-worse", num(100 * (err(lb, 1e-3) / err(lj, 1e-3) - 1), ".0f"))
let("lih-jw-cnot-opt", lj["peephole"]["cnot"])
let("peep-cnot-saving-lih", num(100 * (1 - lj["peephole"]["cnot"] / lj["naive"]["cnot"]), ".0f"))
let("peep-1q-saving-lih", num(100 * (1 - lj["peephole"]["one_qubit"] / lj["naive"]["one_qubit"]), ".0f"))
# error per CNOT, approximately linear regime p2 = 1e-4
epc = [err(r, 1e-4) / r["peephole"]["cnot"] * 1e3 for r in mp if "depolarizing" in r]
let("err-per-cnot-lo", num(min(epc) * 1e3, ".0f"))
let("err-per-cnot-hi", num(max(epc) * 1e3, ".0f"))

# ------------------------------------------------------------------ phase-2 noise
n2 = load("noise_phase2.json")
z = n2["zne_shots"]
zrows = []
for r in z["rows"]:
    zrows.append([r["shots_per_group"]] + [f"{num(r[k]['mean'] * 1e3, '+.2f')} ± {num(r[k]['sem'] * 1e3, '.2f')}"
                                           for k in ("unmitigated", "zne_linear", "zne_richardson")]
                 + [num(r[k]["std"] * 1e3, ".2f") for k in ("unmitigated", "zne_linear", "zne_richardson")]
                 + [num(r["zne_richardson"]["rmse"] * 1e3, ".2f")])
table("zne-shots-table", 8, ["Shots/group", "unmitigated", "linear", "Richardson", "std unmit.", "std lin.", "std Rich.", "RMSE Rich."], zrows)
amp_l = np.mean([r["zne_linear"]["std"] / r["unmitigated"]["std"] for r in z["rows"]])
amp_r = np.mean([r["zne_richardson"]["std"] / r["unmitigated"]["std"] for r in z["rows"]])
let("zne-lin-amp", num(amp_l, ".2f"))
let("zne-rich-amp", num(amp_r, ".2f"))
let("zne-p2", num(z["p2"], ".0e"))
let("zne-unmit-bias", num(z["rows"][-1]["unmitigated"]["mean"] * 1e3, ".1f"))
let("zne-lin-bias", num(z["rows"][-1]["zne_linear"]["mean"] * 1e3, ".1f"))
let("zne-rich-bias", num(z["rows"][-1]["zne_richardson"]["mean"] * 1e3, ".2f"))
sp = n2["spsa_seeds"]
table("spsa-table", 5, ["Shots/group", "median err (mHa)", "IQR (mHa)", "seeds within 1.6 mHa", "seeds"],
      [[r["shots_per_group"], num(r["median"] * 1e3, ".2f"), f"{num(r['q25'] * 1e3, '.2f')}–{num(r['q75'] * 1e3, '.2f')}",
        f"{round(r['frac_chem_acc'] * len(r['errors']))}/{len(r['errors'])}", len(r["errors"])] for r in sp])
let("spsa-100-frac", num(100 * sp[0]["frac_chem_acc"], ".0f"))

# ------------------------------------------------------------------ ansatz ablations
ab = load("ansatz_ablation.json") or {}
ab.update(load("ansatz_depth.json") or {})  # depth ablation was run as a separate process
if "h4" in ab:
    h4 = ab["h4"]
    err_d = [(x["doubles-first"] - x["fci"]) * 1e3 for x in h4]
    err_s = [(x["singles-first"] - x["fci"]) * 1e3 for x in h4]
    table("h4-table", 6, ["spacing (Å)", "HF − FCI", "UCCSD doubles-first", "UCCSD singles-first", "start spread (d-first)", "best"],
          [[num(x["r"], ".1f"), num((x["hf"] - x["fci"]) * 1e3, ".1f"), num(a, ".3f"), num(b, ".3f"),
            num(abs(x["doubles-first_starts"][0] - x["doubles-first_starts"][1]) * 1e3, ".3f"), num(min(a, b), ".3f")]
           for x, a, b in zip(h4, err_d, err_s)])
    best = [min(a, b) for a, b in zip(err_d, err_s)]
    let("h4-worst", num(max(best), ".2f"))
    let("h4-ok", f"{sum(b < 1.6 for b in best)}/{len(best)}")
    let("h4-order-gap", num(max(abs(a - b) for a, b in zip(err_d, err_s)), ".2f"))
    let("h4-first-fail", num(min(x["r"] for x, b in zip(h4, best) if b >= 1.6), ".1f") if any(b >= 1.6 for b in best) else "—")
    let("h4-eq-err", num(best[int(np.argmin([x["fci"] for x in h4]))], ".3f"))
if "depth" in ab:
    dd = collections.defaultdict(list)
    for x in ab["depth"]:
        dd[(x["system"], x["layers"], x["n_params"])].append(x["error"] * 1e3)
    table("depth-table", 6, ["System", "Layers", "Params", "median err (mHa)", "best (mHa)", "starts within 1.6 mHa"],
          [[s, L, n, sci(np.median(e)), sci(min(e)), f"{sum(v < 1.6 for v in e)}/{len(e)}"] for (s, L, n), e in dd.items()])
warm = (load("ansatz_warm.json") or {}).get("warm")
warm = dedupe(warm) if warm else warm
if warm:
    let("warm-ok", f"{sum(x['hea'] - x['cas'] < CHEM for x in warm)}/{len(warm)}")
    let("warm-median", num(np.median([(x["hea"] - x["cas"]) * 1e3 for x in warm]), ".2f"))
    let("cold-median", num(np.median([(x["hea"] - x["cas"]) * 1e3 for x in lir]), ".2f"))
    let("warm-worst", num(max((x["hea"] - x["cas"]) * 1e3 for x in warm), ".1f"))
    let("cold-worst", num(max((x["hea"] - x["cas"]) * 1e3 for x in lir), ".1f"))
    wmax = max(warm, key=lambda x: x["hea"] - x["cas"])
    let("warm-worst-r", num(wmax["r"], ".1f"))

# Placeholders for experiments that have not finished, so the report still compiles.
# The final report is only built once none of these remain (make_numbers prints them).
defined = {line.split()[1] for line in out if line.startswith("#let ")}
pending = [n for n in ("h4-worst", "h4-ok", "h4-order-gap", "h4-first-fail", "h4-eq-err", "warm-ok", "warm-median",
                       "cold-median", "warm-worst") if n not in defined]
pending_tables = [n for n in ("h4-table", "depth-table") if n not in defined]
for n in pending:
    let(n, "PENDING")
for n in pending_tables:
    out.append(f"#let {n} = [PENDING]")
if pending or pending_tables:
    print("PENDING:", pending + pending_tables)

# full tables for the appendix
out.append("#let full-tables = [\n#figure(shot-table, caption: [Shot-noise statistics at the optimal UCCSD parameters (200 repetitions per row; simulated).]) <tab:shots-full>\n"
           "#figure(depol-table, caption: [Depolarizing-noise sweep (phase 1; naive compilation). Errors in mHa vs the exact active-space energy; ZNE columns show absolute error.]) <tab:depol-full>\n]")

(ROOT / "report" / "numbers.typ").write_text("\n".join(out) + "\n", encoding="utf-8")
print("wrote report/numbers.typ")
