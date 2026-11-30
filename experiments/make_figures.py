"""Make every figure in results/figures from the JSON files in results/.

Run after pes.py, optimizers.py and noise_study.py:
    python experiments/make_figures.py
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from common import CHEM_ACC, FIGURES, dedupe, load_json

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
        rows = dedupe(d["rows"])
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


# ------------------------------------------------------------------ phase 2
MAP_LABEL = {"jw": "Jordan-Wigner", "parity": "parity", "bk": "Bravyi-Kitaev", "parity-tapered": "parity, tapered"}
MAP_COLOR = {"jw": C1, "parity": C2, "bk": C3, "parity-tapered": C4}


def mapping_figures():
    rows = load_json("mapping_ablation.json")
    mols = list(dict.fromkeys(r["molecule"] for r in rows))
    maps = list(MAP_LABEL)
    # (a) CNOT counts, naive (hatched, light) vs peephole (solid), per molecule
    fig, ax = plt.subplots(figsize=(7.5, 3.2))
    w = 0.2
    for j, m in enumerate(maps):
        naive = [next(r for r in rows if r["molecule"] == mol and r["mapping"] == m)["naive"]["cnot"] for mol in mols]
        opt = [next(r for r in rows if r["molecule"] == mol and r["mapping"] == m)["peephole"]["cnot"] for mol in mols]
        x = np.arange(len(mols)) + (j - 1.5) * w
        ax.bar(x, naive, w - 0.02, color=MAP_COLOR[m], alpha=0.35, hatch="///", edgecolor="white", linewidth=0)
        ax.bar(x, opt, w - 0.02, color=MAP_COLOR[m], label=MAP_LABEL[m])
    ax.set_yscale("log")
    ax.set_xticks(np.arange(len(mols)), [f"{m}\n({next(r for r in rows if r['molecule'] == m and r['mapping'] == 'jw')['n_qubits']} qubits JW)" for m in mols])
    ax.set(ylabel="CNOTs in UCCSD circuit", title="UCCSD circuit size by mapping (solid: after peephole; faded: naive)")
    ax.legend(fontsize=8, ncol=4, loc="upper left")
    ax.grid(axis="x", visible=False)
    fig.savefig(FIGURES / "mapping_cnots.png")
    plt.close(fig)
    # (b) depolarizing error vs p2 per mapping, H2 and LiH-6q
    noisy = [m for m in mols if "depolarizing" in next(r for r in rows if r["molecule"] == m)]
    fig, axes = plt.subplots(1, len(noisy), figsize=(4.0 * len(noisy), 3.3), sharey=True)
    for ax, mol in zip(axes, noisy):
        for m, mk in zip(maps, "osd^"):
            r = next(r for r in rows if r["molecule"] == mol and r["mapping"] == m)
            p2 = [x["p2"] for x in r["depolarizing"]]
            ax.loglog(p2, [x["error"] * 1e3 for x in r["depolarizing"]], color=MAP_COLOR[m], marker=mk, ms=4,
                      label=f"{MAP_LABEL[m]} ({r['peephole']['cnot']} CNOTs)")
        ax.set(title=f"{mol}, UCCSD at optimal θ", xlabel="CNOT error p2 (p1 = p2/10)")
        chem_acc_band(ax)
        ax.legend(fontsize=7, loc="upper left")
    axes[0].set_ylabel("E − E_exact (mHa)")
    fig.savefig(FIGURES / "mapping_noise.png")
    plt.close(fig)


def mapping_bars():
    """Compact ablation chart for the one-pager: error at p2 = 1e-3 by mapping."""
    rows = load_json("mapping_ablation.json")
    mols = ["H2", "LiH-6q"]
    maps = list(MAP_LABEL)
    fig, ax = plt.subplots(figsize=(4.6, 2.5))
    w = 0.2
    for j, m in enumerate(maps):
        rs = [next(r for r in rows if r["molecule"] == mol and r["mapping"] == m) for mol in mols]
        errs = [next(x["error"] for x in r["depolarizing"] if x["p2"] == 1e-3) * 1e3 for r in rs]
        x = np.arange(len(mols)) + (j - 1.5) * w
        bars = ax.bar(x, errs, w - 0.03, color=MAP_COLOR[m], label=MAP_LABEL[m])
        for b, r in zip(bars, rs):
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() * 1.04, f"{r['peephole']['cnot']}",
                    ha="center", va="bottom", fontsize=6.5, color=MUTED)
    ax.set_xticks(np.arange(len(mols)), ["H2 (UCCSD)", "LiH-6q (UCCSD)"])
    ax.set(ylabel="E − E_exact (mHa)", title="Error at CNOT error 1e-3 by mapping (labels: CNOTs)")
    ax.title.set_fontsize(8.5)
    ax.grid(axis="x", visible=False)
    ax.legend(fontsize=6.5, ncol=2, loc="upper left")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    fig.savefig(FIGURES / "mapping_bars.png")
    plt.close(fig)


def zne_shots_figure():
    d = load_json("noise_phase2.json")["zne_shots"]
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    shots = np.array([r["shots_per_group"] for r in d["rows"]])
    for k, (key, lab, col, mk) in enumerate((("unmitigated", "unmitigated", C1, "o"),
                                             ("zne_linear", "ZNE linear (λ=1,3)", C3, "^"),
                                             ("zne_richardson", "ZNE Richardson (λ=1,3,5)", C2, "s"))):
        m = np.array([r[key]["mean"] for r in d["rows"]]) * 1e3
        s = np.array([r[key]["std"] for r in d["rows"]]) * 1e3
        x = shots * (1.12 ** (k - 1))  # small horizontal offset so the error bars don't overlap
        ax.errorbar(x, m, yerr=s, color=col, marker=mk, ms=5, capsize=3, lw=1.5, label=lab)
    ax.set_xscale("log")
    ax.axhline(0, color=INK, lw=0.8)
    ax.axhspan(-1.6, 1.6, color=GRID, alpha=0.7, lw=0)
    ax.text(shots[-1] * 1.25, -4.5, "±1.6 mHa", color=MUTED, fontsize=8, ha="right")
    ax.set(xlabel="shots per QWC group (per noise scale)", ylabel="E − E_exact (mHa), mean ± 1 std",
           title=f"H2 UCCSD, p2 = {d['p2']:.0e}: ZNE removes bias, amplifies spread")
    ax.legend(fontsize=8)
    fig.savefig(FIGURES / "zne_shots.png")
    plt.close(fig)


def ansatz_figures():
    from common import RESULTS
    d = load_json("ansatz_ablation.json") if (RESULTS / "ansatz_ablation.json").exists() else {}
    if (RESULTS / "ansatz_depth.json").exists():  # depth ablation was run as a separate process
        d.update(load_json("ansatz_depth.json"))
    if "h4" in d:
        rows = d["h4"]
        r = [x["r"] for x in rows]
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.4))
        a1.plot(r, [x["fci"] for x in rows], color=INK, lw=1.2, label="FCI")
        a1.plot(r, [x["hf"] for x in rows], color=C1, ls="--", marker="s", ms=4, label="Hartree-Fock")
        a1.plot(r, [x["doubles-first"] for x in rows], color=C2, marker="o", ms=4, label="UCCSD (doubles first)")
        a1.plot(r, [x["singles-first"] for x in rows], color=C3, ls=":", marker="^", ms=4, label="UCCSD (singles first)")
        a1.set(xlabel="H–H spacing (Å)", ylabel="energy (Ha)", title="Linear H4 / STO-3G (4e, 4o; 8 qubits)")
        a1.legend(fontsize=8)
        for key, col, ls, mk in (("hf", C1, "--", "s"), ("doubles-first", C2, "-", "o"), ("singles-first", C3, ":", "^")):
            a2.semilogy(r, [max(x[key] - x["fci"], 1e-12) * 1e3 for x in rows], color=col, ls=ls, marker=mk, ms=4)
        a2.set(xlabel="H–H spacing (Å)", ylabel="E − E_FCI (mHa)", title="error vs FCI")
        chem_acc_band(a2)
        fig.savefig(FIGURES / "h4_pes.png")
        plt.close(fig)
    if "depth" in d:
        rows = d["depth"]
        systems = list(dict.fromkeys(x["system"] for x in rows))
        fig, axes = plt.subplots(1, len(systems), figsize=(4.2 * len(systems), 3.2), sharey=True)
        for ax, s in zip(axes, systems):
            for L in sorted({x["layers"] for x in rows}):
                e = np.array([x["error"] for x in rows if x["system"] == s and x["layers"] == L]) * 1e3
                ax.scatter(np.full(len(e), L) + np.linspace(-0.12, 0.12, len(e)), np.maximum(e, 1e-9), color=C1, s=18, zorder=3)
                ax.plot([L - 0.2, L + 0.2], [np.median(np.maximum(e, 1e-9))] * 2, color=INK, lw=2)
            ax.set_yscale("log")
            ax.set(title=f"{s}: HEA depth (5 random starts; bar = median)", xlabel="layers L")
            chem_acc_band(ax)
        axes[0].set_ylabel("E − E_exact (mHa)")
        fig.savefig(FIGURES / "hea_depth.png")
        plt.close(fig)
    from common import RESULTS
    if (RESULTS / "ansatz_warm.json").exists():
        warm = dedupe(load_json("ansatz_warm.json")["warm"])
        cold = dedupe(load_json("pes.json")["LiH-6q"]["rows"])
        fig, ax = plt.subplots(figsize=(5.2, 3.3))
        ax.semilogy([x["r"] for x in cold], [max(x["hea"] - x["cas"], 1e-12) * 1e3 for x in cold], color=C1, ls=":",
                    marker="^", ms=4, label="cold restarts (best of 2), phase 1")
        ax.semilogy([x["r"] for x in warm], [max(x["hea"] - x["cas"], 1e-12) * 1e3 for x in warm], color=C2,
                    marker="o", ms=4, label="warm start from neighbour")
        ax.set(xlabel="bond length (Å)", ylabel="E − E_exact (mHa)", title="LiH-6q HEA (L = 3): warm vs cold starts")
        chem_acc_band(ax)
        ax.legend(fontsize=8)
        fig.savefig(FIGURES / "hea_warm_start.png")
        plt.close(fig)


if __name__ == "__main__":
    import sys
    FIGURES.mkdir(parents=True, exist_ok=True)
    parts = sys.argv[1:] or ["phase1", "phase2"]
    if "phase1" in parts:
        pes_figures()
        optimizer_figures()
        noise_figures()
    if "phase2" in parts:
        mapping_figures()
        mapping_bars()
        zne_shots_figure()
        ansatz_figures()
    print("figures written to", FIGURES)
