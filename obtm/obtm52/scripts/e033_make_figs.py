"""E033-1: the OBTM <= 52 paper figures, read ONLY from verified result JSONs (results/E019, E031, E032) and the
hash-pinned depth-11 production ledger (artifacts/E031/d11/ledger.jsonl, sha256 recorded in
results/E031/d11_full_certified.json).  Mirrors scripts/e018_make_figs.py (same style).

    python3 -I scripts/e033_make_figs.py <outdir>      (needs matplotlib)

fig_obtm52_budget.{pdf,png}:      the two budget cases max(17 + 15, 16 + 16) + 20, every term read from the global
                                  certificate and the independent stage-3 search.
fig_d11_breakdown.{pdf,png}:      the depth-11 certificate census (6 dual statuses, PEEL, PIG), log scale.
fig_d11_chunks.{pdf,png}:         per-chunk summed step wall time vs residual-row fraction, all chunks of the ledger.
fig_obtm_stage3_dist.{pdf,png}:   OBTM stage-3 layers (cells, raw), E032 asserted equal to E019 layer by layer.
fig_proof_deps.{pdf,png}:         (E035) the proof-dependency diagram: stages, bridges, transport and the sticker model.
Monochrome-safe: black/grey only, hatches and markers distinguish series."""
import hashlib
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STYLE = {"font.family": "serif", "font.size": 9, "axes.linewidth": 0.6, "axes.edgecolor": "#333333",
         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.color": "#333333", "ytick.color": "#333333",
         "axes.labelcolor": "#111111", "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
         "savefig.dpi": 300, "figure.dpi": 150, "mathtext.fontset": "dejavuserif", "svg.hashsalt": "e033", "pdf.compression": 6}
META = {"pdf": {"CreationDate": None, "ModDate": None, "Producer": "matplotlib", "Creator": "e033_make_figs.py"},
        "png": {"Software": "e033_make_figs.py"}}


def J(rel):
    with open(os.path.join(ROOT, "results", rel)) as f:
        return json.load(f)


def save(fig, out, name):
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), metadata=META[ext])
    plt.close(fig)


def g(n):
    return f"{n:,}"


def fig_budget(out):
    gc, s3 = J("E032/obtm52_global_certificate.json"), J("E032/indep_obtm_stage3_exact.json")
    s12 = max(s["stage12_max"] for s in gc["strata"])
    d3 = max(x["depth"] for x in s3["layers"] if x["cells"] > 0)
    s4 = gc["stage4"]["max"]
    cases = [(f"stage 1+2 = {s12}\nend outside $B_{{16}}$", [s12, d3 - 1, s4]),
             (f"stage 1+2 $\\leq$ {s12 - 1}\nend anywhere in $E_3$", [s12 - 1, d3, s4])]
    tot = max(sum(c[1]) for c in cases)
    assert tot == gc["bound"]["total"] and all(sum(c[1]) == tot for c in cases)
    fig, ax = plt.subplots(figsize=(5.6, 2.2))
    styles = [dict(color="#3a3a3a", hatch=""), dict(color="#9a9a9a", hatch="//"), dict(color="#e4e4e4", hatch="")]
    names = ["stages 1+2 (certified)", "stage 3 ($H_3^{OBTM}$)", "stage 4 (3x3x3, cited)"]
    for i, (lab, parts) in enumerate(cases):
        left = 0
        for j, (v, st) in enumerate(zip(parts, styles)):
            ax.barh(i, v, left=left, height=0.55, edgecolor="black", linewidth=0.6, label=names[j] if i == 0 else None,
                    **st)
            ax.text(left + v / 2, i, str(v), ha="center", va="center", fontsize=8,
                    color="white" if j == 0 else "black",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none") if j == 1 else None, zorder=6)
            left += v
        ax.text(left + 0.6, i, f"= {left}", va="center", fontsize=8.5)
    ax.set_yticks(range(len(cases)))
    ax.set_yticklabels([c[0] for c in cases], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(0, tot + 6)
    ax.set_xlabel(f"OBTM moves (bound = max of the two cases = {tot})")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=3, fontsize=7)
    save(fig, out, "fig_obtm52_budget")


def fig_d11(out):
    cen = J("E031/d11_census.json")
    st = cen["status_counts"]
    rows = [("C46_ONLY", st["CLOSED_C46_ONLY"], 0), ("11_MIXED", st["CLOSED_11_MIXED"], 0),
            ("12_SS5", st["CLOSED_12_SS5"], 0), ("C18_ONLY", st["CLOSED_C18_ONLY"], 1),
            ("18_MIXED", st["CLOSED_18_MIXED"], 1), ("18_SS5", st["CLOSED_18_SS5"], 1),
            ("residual PEEL", cen["residual_verdicts"]["PEEL"], 2), ("residual PIG", cen["residual_verdicts"]["PIG"], 2)]
    assert sum(r[1] for r in rows) == cen["depth11_classes"] == cen["totals"]["rows"]
    fig, ax = plt.subplots(figsize=(5.4, 3.0))
    cols = [dict(color="#2b2b2b", hatch=""), dict(color="#8c8c8c", hatch="//"), dict(color="white", hatch="xx")]
    for i, (lab, n, k) in enumerate(rows):
        ax.barh(i, n, height=0.62, edgecolor="black", linewidth=0.6, **cols[k])
        ax.text(n * 1.25, i, g(n), va="center", fontsize=7.5)
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.set_xlim(1e3, 6e10)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.5)
    ax.invert_yaxis()
    ax.grid(axis="x", which="major", color="#d9d9d9", linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel(f"depth-11 classes (of {g(cen['depth11_classes'])}, log scale)")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=c["color"], hatch=c["hatch"], edgecolor="black", label=l) for c, l in
                       zip(cols, ["dual, code-46 anchor", "dual, code-18/56 anchor", "residual primal"])],
              loc="lower right", fontsize=7)
    save(fig, out, "fig_d11_breakdown")


def fig_chunks(out):
    d11 = J("E031/d11_full_certified.json")
    p = os.path.join(ROOT, d11["ledger"]["path"])
    raw = open(p, "rb").read()
    assert hashlib.sha256(raw).hexdigest() == d11["ledger"]["sha256"], "ledger hash differs from the recorded one"
    L = [json.loads(l) for l in raw.decode().splitlines() if l.strip()]
    assert len(L) == d11["ledger"]["lines"] == d11["census"]["chunks"] and all(x["status"] == "OK" for x in L)
    assert sorted(x["chunk"] for x in L) == list(range(len(L)))
    xs = [x["counts"]["residual_rows"] / x["counts"]["chunk_rows"] for x in L]
    ys = [sum(s["wall_s"] for s in x["stages"].values()) / 60 for x in L]
    last = [i for i, x in enumerate(L) if x["counts"]["chunk_rows"] != max(y["counts"]["chunk_rows"] for y in L)]
    assert sum(x["counts"]["chunk_rows"] for x in L) == d11["census"]["depth11_classes"]
    fig, ax = plt.subplots(figsize=(5.4, 3.2))
    full = [i for i in range(len(L)) if i not in last]
    ax.scatter([100 * xs[i] for i in full], [ys[i] for i in full], s=7, color="black", alpha=0.55, linewidths=0,
               label=f"{len(full)} chunks of {g(L[full[0]]['counts']['chunk_rows'])} classes")
    if last:
        ax.scatter([100 * xs[i] for i in last], [ys[i] for i in last], s=22, marker="^", facecolors="white",
                   edgecolors="black", linewidths=0.8,
                   label=f"last chunk ({g(L[last[0]]['counts']['chunk_rows'])} classes)")
    ax.set_xscale("log")
    ax.set_xlabel("residual rows in the chunk (% of the chunk, log scale)")
    ax.set_ylabel("summed step wall time (minutes)")
    ax.grid(color="#e3e3e3", linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc="upper left", fontsize=7.5)
    save(fig, out, "fig_d11_chunks")
    return len(L)


def fig_stage3(out):
    a, b = J("E032/indep_obtm_stage3_exact.json"), J("E019/obtm_stage3_exact.json")
    L = sorted(a["layers"], key=lambda x: x["depth"])
    M = sorted(b["layers"], key=lambda x: x["depth"])
    assert [(x["depth"], x["cells"], x["raw"]) for x in L] == [(x["depth"], x["cells"], x["raw"]) for x in M]
    assert sum(x["cells"] for x in L) == a["totals"]["cells"] and sum(x["raw"] for x in L) == a["totals"]["raw"]
    d = [x["depth"] for x in L]
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=14))
    ax.grid(axis="y", which="major", color="#d9d9d9", linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.plot(d, [x["raw"] for x in L], color="#7a7a7a", lw=1.4, ls="--", marker="s", ms=4.5, mfc="white",
            mec="#555555", mew=1.0, label=f"raw states (total {g(a['totals']['raw'])})")
    ax.plot(d, [x["cells"] for x in L], color="black", lw=1.6, marker="o", ms=4.5,
            label=f"cells under $D_{{4h}}$ (total {g(a['totals']['cells'])})")
    top = L[-1]
    ax.annotate(f"depth {top['depth']} ($B_{{16}}$): {g(top['cells'])} cells,\n{g(top['raw'])} raw states",
                xy=(top["depth"], top["cells"]), xytext=(top["depth"] - 7.2, 3e5), fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="black"))
    ax.set_xlabel(r"stage-3 depth (moves in the 20-move alphabet $H_3^{OBTM}$)")
    ax.set_ylabel("count per layer")
    ax.set_xticks(d)
    ax.set_ylim(0.5, 2e13)
    ax.legend(loc="upper left", fontsize=7.5)
    save(fig, out, "fig_obtm_stage3_dist")


def fig_deps(out):
    """E035: proof-dependency diagram. Every number is read from the E034 global certificate and E032 stage-3 search."""
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    gc, s3 = J("E034/obtm52_global_certificate.json"), J("E032/indep_obtm_stage3_exact.json")
    s12 = max(s["stage12_max"] for s in gc["strata"])
    d3 = max(x["depth"] for x in s3["layers"] if x["cells"] > 0)
    s4, tot = gc["stage4"]["max"], gc["bound"]["total"]
    assert max(s12 + d3 - 1, s12 - 1 + d3) + s4 == tot
    fig, ax = plt.subplots(figsize=(6.5, 3.9))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.3)
    ax.axis("off")
    box = {}

    def node(key, x, y, w, h, text, fc="white", lw=0.7, fs=6.9):
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.03,rounding_size=0.1",
                                    fc=fc, ec="black", lw=lw, zorder=2))
        ax.text(x, y, text, ha="center", va="center", fontsize=fs, zorder=3, linespacing=1.3)
        box[key] = (x, y, w, h)

    def arrow(a, b):
        (xa, ya, wa, ha), (xb, yb, wb, hb) = box[a], box[b]
        lim_a, lim_b = 0.35 * wa, 0.35 * wb
        sx = xa + max(-lim_a, min(lim_a, (xb - xa) * 0.5))
        ex = xb + max(-lim_b, min(lim_b, (xa - xb) * 0.5))
        ax.add_patch(FancyArrowPatch((sx, ya + ha / 2 + 0.03), (ex, yb - hb / 2 - 0.03), arrowstyle="-|>",
                                     mutation_scale=7, lw=0.6, color="#333333", shrinkA=0, shrinkB=0, zorder=1))

    node("thm", 5, 5.7, 7.6, 0.7, f"Main theorem (Theorem 1, composition in Section 7): every $4\\times4\\times4$ "
         f"position is solved\nin at most $\\max({s12}+{d3 - 1},\\,{s12 - 1}+{d3})+{s4}={tot}$ OBTM moves",
         fc="#e8e8e8", lw=0.9, fs=7.3)
    y1, w1, h1 = 3.95, 1.86, 1.2
    node("s12", 1.0, y1, w1, h1, f"Stages 1+2: $\\leq{s12}$\nall phase-1 classes,\ncertificates to\ndepth 12 (Sec. 4)")
    node("b1", 3.0, y1, w1, h1, "Bridge 1:\nentry to $E_3$\n(Lemma B1a, Sec. 5;\nproof in App. C)")
    node("s3", 5.0, y1, w1, h1, f"Stage 3: $\\leq{d3}$,\n$\\leq{d3 - 1}$ outside $B_{{16}}$\n($H_3$ search by two\nprograms, Sec. 5)")
    node("b2", 7.0, y1, w1, h1, "Bridge 2: collapse\nto $3\\times3\\times3$\n(Lemma B2*, Sec. 5;\nproof in App. C)")
    node("s4", 9.0, y1, w1, h1, f"Stage 4: $\\leq{s4}$\n$3\\times3\\times3$ diameter\n(Rokicki et al.,\ncited)", fc="#f2f2f2")
    y2, h2 = 2.1, 0.9
    node("tr", 1.75, y2, 3.1, h2, "Class transport (Sec. 6):\nrepresentatives $\\to$ whole classes;\nfacts F1–F19, two programs")
    node("ss", 5.0, y2, 2.9, h2, "Switch rule (Lemma SS, App. A):\npartner cuts and\n$B_{16}$ escapes")
    node("fc", 8.25, y2, 3.1, h2, "Sticker lemmas (App. C):\nlegality, wing sign, collapse;\nfacts F20–F26")
    node("model", 5, 0.5, 9.6, 0.62, "96-sticker model (Sec. 2): labelled configurations in $\\mathrm{Sym}(96)$;\n"
         "reachable group $G$ generated by the OBTM moves and the rotations", fc="#f2f2f2")
    for k in ("s12", "b1", "s3", "b2", "s4"):
        arrow(k, "thm")
    for a, b in (("tr", "s12"), ("tr", "b1"), ("ss", "b1"), ("ss", "s3"), ("fc", "b1"), ("fc", "b2"),
                 ("model", "tr"), ("model", "ss"), ("model", "fc")):
        arrow(a, b)
    save(fig, out, "fig_proof_deps")

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "paper/figs")
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update(STYLE)
    fig_budget(out)
    fig_d11(out)
    n = fig_chunks(out)
    fig_stage3(out)
    fig_deps(out)
    names = ("fig_obtm52_budget", "fig_d11_breakdown", "fig_d11_chunks", "fig_obtm_stage3_dist", "fig_proof_deps")
    print(json.dumps({"figures": sorted(f for f in os.listdir(out) if f.startswith(names)), "ledger_chunks": n}))
