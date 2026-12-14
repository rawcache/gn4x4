"""E018-A: the two paper figures, read ONLY from verified result JSONs (results/E012, E015, E016, E017).

    python -I scripts/e018_make_figs.py <outdir>      (needs matplotlib + numpy; e.g. the read-only research venv)

fig1_phase1_obtm_vs_bt.{pdf,png}: exact r54 phase-1 class counts per depth, OBTM (E015) vs BT (E012).
fig2_stage3_bt_dist.{pdf,png}:    BT stage-3 layer counts (cells under D4h and raw states), E017 independent BFS,
                                  asserted equal layer by layer to E016 before plotting.
Monochrome-safe: black/grey only, distinct markers and line styles, one shared log axis per figure."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def J(rel):
    with open(os.path.join(ROOT, "results", rel)) as f:
        return json.load(f)


def grouped(n):
    return f"{n:,}"


STYLE = {"font.family": "serif", "font.size": 9, "axes.linewidth": 0.6, "axes.edgecolor": "#333333",
         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.color": "#333333", "ytick.color": "#333333",
         "axes.labelcolor": "#111111", "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
         "savefig.dpi": 300, "figure.dpi": 150}


def axes_common(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=14))
    ax.grid(axis="y", which="major", color="#d9d9d9", linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def fig1(out):
    bt, ob = J("E012/bt_phase1_exact.json"), J("E015/obtm_phase1_exact.json")
    assert bt["visited"] == bt["classes_total"] == ob["visited"] == ob["classes_total"]
    bl = sorted(bt["layers"], key=lambda x: x["depth"])
    ol = sorted(ob["layers"], key=lambda x: x["depth"])
    assert sum(x["classes"] for x in bl) == bt["classes_total"] and sum(x["classes"] for x in ol) == ob["classes_total"]
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    axes_common(ax)
    ax.plot([x["depth"] for x in ol], [x["classes"] for x in ol], color="#7a7a7a", lw=1.4, ls="--", marker="s", ms=4.5,
            mfc="white", mec="#555555", mew=1.0, label=f"OBTM ({ob['moves']} moves), diameter {ob['diameter']}")
    ax.plot([x["depth"] for x in bl], [x["classes"] for x in bl], color="black", lw=1.6, marker="o", ms=4.5,
            label=f"BT ({bt['moves']} moves), diameter {bt['diameter']}")
    dmax = bl[-1]
    pct = 100 * dmax["classes"] / bt["classes_total"]
    ax.annotate(f"BT depth {dmax['depth']}: {grouped(dmax['classes'])} classes\n({pct:.3f}% of all classes)",
                xy=(dmax["depth"], dmax["classes"]), xytext=(dmax["depth"] - 3.9, 600),
                fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.6, color="black"))
    omax = ol[-1]
    ax.annotate(f"OBTM depth {omax['depth']}:\n{grouped(omax['classes'])} classes",
                xy=(omax["depth"], omax["classes"]), xytext=(omax["depth"] - 2.25, 12),
                fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555"))
    ax.set_xlabel("phase-1 depth (moves to the 18 literal targets)")
    ax.set_ylabel(f"symmetry classes (of {grouped(bt['classes_total'])})")
    ax.set_xticks(range(0, ob["diameter"] + 1))
    ax.set_ylim(1, 3e10)
    ax.legend(loc="upper left", fontsize=7.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"fig1_phase1_obtm_vs_bt.{ext}"))
    plt.close(fig)


def fig2(out):
    e16, e17 = J("E016/bt_stage3_exact.json"), J("E017/indep_bt_stage3_exact.json")
    L = sorted(e17["layers"], key=lambda x: x["depth"])
    M = sorted(e16["layers"], key=lambda x: x["depth"])
    assert [(x["depth"], x["cells"], x["raw"]) for x in L] == [(x["depth"], x["cells"], x["raw"]) for x in M]
    assert sum(x["cells"] for x in L) == e17["totals"]["cells"] and sum(x["raw"] for x in L) == e17["totals"]["raw"]
    d = [x["depth"] for x in L]
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    axes_common(ax)
    ax.plot(d, [x["raw"] for x in L], color="#7a7a7a", lw=1.4, ls="--", marker="s", ms=4.5, mfc="white",
            mec="#555555", mew=1.0, label=f"raw states (total {grouped(e17['totals']['raw'])})")
    ax.plot(d, [x["cells"] for x in L], color="black", lw=1.6, marker="o", ms=4.5,
            label=f"cells under $D_{{4h}}$ (total {grouped(e17['totals']['cells'])})")
    c14, c15 = L[14], L[15]
    ax.annotate(f"depth 14: {grouped(c14['cells'])} cells", xy=(14, c14["cells"]), xytext=(8.3, 3e6),
                fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.6, color="black"))
    ax.annotate(f"depth 15: {c15['cells']} cells, {c15['raw']} raw states\n(all strict maxima)",
                xy=(15, c15["cells"]), xytext=(8.4, 1.2), fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="black"))
    ax.set_xlabel(r"stage-3 depth (moves in the 29-move alphabet $H_3^{BT}$)")
    ax.set_ylabel("count per layer")
    ax.set_xticks(d)
    ax.set_ylim(0.5, 2e13)
    ax.legend(loc="upper left", fontsize=7.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"fig2_stage3_bt_dist.{ext}"))
    plt.close(fig)


if __name__ == "__main__":
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update(STYLE)
    fig1(out)
    fig2(out)
    print(json.dumps({"figures": sorted(f for f in os.listdir(out) if f.startswith("fig"))}))
