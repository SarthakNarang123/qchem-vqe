"""Make every figure in results/figures from the JSON files in results/.

Run after pes.py, optimizers.py and noise_study.py:
    python experiments/make_figures.py
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from common import CHEM_ACC, FIGURES, load_json

# Fixed categorical order (never cycled); reference lines in neutral ink.
C1, C2, C3, C4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "figure.dpi": 150, "savefig.bbox": "tight", "font.size": 9, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 2, "legend.frameon": False, "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb",
})
METHOD = {"hf": ("Hartree-Fock", C1, "--", "s"), "uccsd": ("VQE-UCCSD", C2, "-", "o"),
          "hea": ("VQE-HEA (best restart)", C3, ":", "^")}


def chem_acc_band(ax):
    ax.axhline(CHEM_ACC * 1e3, color=MUTED, lw=1, ls="--")
    ax.text(ax.get_xlim()[1], CHEM_ACC * 1e3 * 1.15, "chemical accuracy 1.6 mHa", ha="right",
            va="bottom", color=MUTED, fontsize=8)


def pes_figures():
    data = load_json("pes.json")
    for name, d in data.items():
        rows = d["rows"]
        r = np.array([x["r"] for x in rows])
        ref = np.array([x["cas"] for x in rows])
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.4))
        a1.plot(r, [x["fci"] for x in rows], color=INK, lw=1.2, label="FCI (all orbitals)")
        if name.startswith("LiH"):
            a1.plot(r, ref, color=MUTED, lw=1.2, ls="-.", label="exact in active space")
        for m, (lab, col, ls, mk) in METHOD.items():
            if m in rows[0]:
                e = np.array([x[m] for x in rows])
                a1.plot(r, e, color=col, ls=ls, marker=mk, ms=4, lw=1.5, label=lab)
                err = np.maximum(e - ref, 1e-12) * 1e3
                a2.semilogy(r, err, color=col, ls=ls, marker=mk, ms=4, lw=1.5, label=lab)
        a1.set(xlabel="bond length (Å)", ylabel="energy (Ha)", title=f"{name} / STO-3G potential energy curve")
        a1.legend(fontsize=8)
        a2.set(xlabel="bond length (Å)", ylabel="E − E_exact(active space)  (mHa)",
               title="error vs exact (log scale)", ylim=(1e-10, 1e3))
        chem_acc_band(a2)
        a2.legend(fontsize=8, loc="lower right")
        fig.savefig(FIGURES / f"pes_{name}.png")
        plt.close(fig)


def optimizer_figures():
    data = load_json("optimizers.json")
    groups = sorted({(x["system"], x["ansatz"]) for x in data})
    fig, axes = plt.subplots(1, len(groups), figsize=(3.2 * len(groups), 3.2), sharey=True)
    cols = {"cobyla": (C1, "COBYLA"), "lbfgsb": (C2, "L-BFGS-B + param-shift"), "spsa": (C3, "SPSA")}
    for ax, (sysname, ans) in zip(axes, groups):
        for method, (col, lab) in cols.items():
            for i, x in enumerate(v for v in data if v["system"] == sysname and v["ansatz"] == ans
                                  and v["method"] == method):
                err = np.maximum(np.array(x["trace_error"]), 1e-12) * 1e3
                ax.loglog(np.maximum(x["trace_evals"], 1), err, color=col, lw=1, alpha=0.8,
                          label=lab if i == 0 else None)
        ax.set(title=f"{sysname}, {ans}", xlabel="energy evaluations")
        chem_acc_band(ax)
    axes[0].set_ylabel("E − E_exact (mHa)")
    axes[0].legend(fontsize=7, loc="lower left")
    fig.suptitle("Optimizer convergence (5 random starts each, noiseless)", y=1.02)
    fig.savefig(FIGURES / "optimizer_convergence.png")
    plt.close(fig)


def noise_figures():
    d = load_json("noise.json")
    # shot noise std vs total shots
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    for (name, s), col, mk in zip(d["shots"].items(), (C1, C2), ("o", "s")):
        tot = np.array([x["total_shots"] for x in s["rows"]])
        std = np.array([x["std"] for x in s["rows"]]) * 1e3
        ax.loglog(tot, std, color=col, marker=mk, ms=5, label=f"{name} ({s['n_groups']} QWC groups)")
        ax.loglog(tot, std[0] * np.sqrt(tot[0] / tot), color=col, lw=1, ls=":")
    ax.axhline(CHEM_ACC * 1e3, color=MUTED, lw=1, ls="--")
    ax.text(ax.get_xlim()[0] * 1.3, CHEM_ACC * 1e3 * 1.2, "1.6 mHa", color=MUTED, fontsize=8)
    ax.set(xlabel="total shots per energy estimate", ylabel="std of energy estimate (mHa)",
           title="Shot noise at the optimal parameters\n(dotted: 1/√N)")
    ax.legend(fontsize=8)
    fig.savefig(FIGURES / "shot_noise.png")
    plt.close(fig)

    # depolarizing sweep
    dep = d["depolarizing"]
    fig, axes = plt.subplots(1, len(dep), figsize=(3.4 * len(dep), 3.3), sharey=True)
    for ax, (name, s) in zip(axes, dep.items()):
        rows = [x for x in s["rows"] if x["p2"] > 0]
        p2 = np.array([x["p2"] for x in rows])
        series = [("fixed", "noiseless-optimal θ", C1, "-", "o"),
                  ("reopt_noisy", "re-optimized under noise", C3, ":", "^"),
                  ("zne_richardson", "ZNE (Richardson, λ=1,3,5)", C2, "--", "s")]
        for key, lab, col, ls, mk in series:
            if key in rows[0]:
                ax.loglog(p2, np.maximum(np.abs([x[key] for x in rows]), 1e-12) * 1e3, color=col, ls=ls,
                          marker=mk, ms=4, label=lab)
        g = s["gates"]
        ax.set(xlabel="CNOT error p2 (p1 = p2/10)", title=f"{name}\n{g['cnot']} CNOTs, {g['one_qubit']} 1q gates")
        chem_acc_band(ax)
    axes[0].set_ylabel("|E − E_exact| (mHa)")
    axes[0].legend(fontsize=7, loc="lower right")
    fig.savefig(FIGURES / "depolarizing_sweep.png")
    plt.close(fig)


if __name__ == "__main__":
    FIGURES.mkdir(parents=True, exist_ok=True)
    pes_figures()
    optimizer_figures()
    noise_figures()
    print("figures written to", FIGURES)
