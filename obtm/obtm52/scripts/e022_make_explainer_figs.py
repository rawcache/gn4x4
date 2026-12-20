"""E022-0: figures and value sheet for the non-technical explainer of the BT <= 50 result.

    python3 -I scripts/e022_make_explainer_figs.py            # figures + results/E022/explainer_values.json
    python3 -I scripts/e022_make_explainer_figs.py --tex      # paper/explainer/bt50_explainer.tex from the .md
    python3 -I scripts/e022_make_explainer_figs.py --check    # every number in paper/explainer/*.md|.tex is sourced

Every number drawn or printed comes from the verified result files of E012-E017 through the paper's value registry
(scripts/e018_paper_values.py, each key names its JSON and field) or, for the 4x4x4 position count, from
results/E002/n4_c4_result.json, which is re-derived here from the closed formula 7! 3^6 24!^2 / 4!^6.  Nothing is
hand-typed.  Palette: categorical slots 1-3 of the dataviz reference palette (validated all-pairs for colour-vision
deficiency); every coloured mark also carries a text label and a hatch so the figures survive greyscale printing.
Needs matplotlib (the research venv); outputs vector PDF + 200 dpi PNG under paper/explainer/figs/."""
import json
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import e018_paper_values as V  # noqa: E402

FIGDIR = os.path.join(ROOT, "paper", "explainer", "figs")
OUT = os.path.join(ROOT, "results", "E022", "explainer_values.json")
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, MUTED = "#191919", "#666666", "#e3e3e3", "#c8c8c8"


def raw(key):
    return V.VALUES[key][0]()


def values():
    e2 = json.load(open(os.path.join(ROOT, "results", "E002", "n4_c4_result.json")))
    f = math.factorial
    n444 = f(7) * 3 ** 6 * f(24) ** 2 // f(4) ** 6
    assert int(e2["N_states"]) == n444, "E002 position count disagrees with the closed formula"
    p1 = int(raw("p1.classes"))
    d10 = int(raw("p1.dmax_classes"))
    v = {
        "n444_positions": n444, "n444_digits": len(str(n444)), "stickers_444": 6 * 4 * 4,
        "ob.moves": int(raw("ob.moves")), "p1.moves": int(raw("p1.moves")),
        "ob.diameter": int(raw("ob.diameter")), "p1.diameter": int(raw("p1.diameter")),
        "bound.s12": int(raw("bound.s12")), "bound.s3": int(raw("bound.s3")), "bound.s3j": int(raw("bound.s3j")),
        "bound.rokicki": int(raw("bound.rokicki")), "bound.s123": int(raw("bound.s123")), "bound.total": int(raw("bound.total")),
        "p1.classes": p1, "p1.raw": int(raw("p1.raw")), "p1.dmax_classes": d10,
        "p1.le9_classes": p1 - d10, "p1.le9_pct": 100.0 * (p1 - d10) / p1, "p1.d10_pct": 100.0 * d10 / p1,
        "s3.raw": int(raw("s3.raw")), "s3.cells": int(raw("s3.cells")), "b2.order": int(raw("b2.order")),
        "s3.d14": int(raw("s3.d14")), "s3.d15_cells": int(raw("s3.d15_cells")), "s3.d15_raw": int(raw("s3.d15_raw")),
        "s3.layers_cells": [int(raw(f"s3.L{d}.cells")) for d in range(16)],
        "ns.maxres": int(raw("ns.maxres")), "d10.records": int(raw("d10.records")),
        "cuts_per_pairing": 2 ** 12 // 2 // 2,   # 12 identical-wing swaps, even ones only, up to complement
        "e2e.cubes": int(raw("e2e.cubes")), "e2e.pass": int(raw("e2e.pass")), "e2e.max": int(raw("e2e.max")), "pw.total": int(raw("pw.total")),
    }
    tin = open(os.path.join(ROOT, "paper", "src", "bt50_paper.tex.in")).read()
    v["history_bounds"] = [[m, int(n)] for m, n in re.findall(r"^(OBTM|BT) & (\d+) &", tin, re.M)]  # REPORTED
    assert v["bound.s12"] + v["bound.s3j"] + v["bound.rokicki"] == v["bound.total"]
    assert sum(v["s3.layers_cells"]) == v["s3.cells"] and v["s3.layers_cells"][14] == v["s3.d14"]
    assert v["cuts_per_pairing"] == v["ns.maxres"] + 1
    v["sources"] = {"n444_positions": "results/E002/n4_c4_result.json:N_states (= 7! 3^6 24!^2 / 4!^6)",
                    "other": "scripts/e018_paper_values.py registry over results/E012..E017 (key = registry key)",
                    "cuts_per_pairing": "2^12 identical-wing swaps / 2 (even) / 2 (complement); lemma pig",
                    "history_bounds": "paper/src/bt50_paper.tex.in tab:history (published bounds, REPORTED)"}
    return v


def sci(x, digits=2):
    e = int(math.floor(math.log10(x)))
    return f"{x / 10 ** e:.{digits}f}" + r"$\times10^{" + str(e) + "}$"


def style(plt):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": 0.6,
                         "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK,
                         "text.color": INK, "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "hatch.linewidth": 0.6, "hatch.color": "white", "savefig.bbox": "tight",
                         "savefig.pad_inches": 0.04})


def save(fig, name):
    os.makedirs(FIGDIR, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIGDIR, f"{name}.{ext}"), dpi=200,
                    metadata={"CreationDate": None} if ext == "pdf" else None)


def recessive(ax, axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=axis, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)


def fig1(v, plt):
    from matplotlib.patches import FancyBboxPatch
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [2.5, 1.0], "wspace": 0.35})
    groups = [("Outer-block metric", BLUE, "//", [([1], ""), ([1, 2], ""), ([3, 4], ""), ([4], "")],
               f"4 blocks per axis\n$\\times$ 3 turn sizes $\\times$ 3 axes\n= {v['ob.moves']} moves"),
              ("Block-turn metric", ORANGE, "\\\\", [([1], ""), ([2], "new"), ([3], "new"), ([4], ""),
                                                           ([1, 2], ""), ([2, 3], "new")],
               f"6 blocks per axis\n$\\times$ 3 turn sizes $\\times$ 3 axes\n= {v['p1.moves']} moves")]
    x = 0.0
    for title, col, hatch, blocks, foot in groups:
        x0 = x
        for layers, tag in blocks:
            for row in range(1, 5):
                on = row in layers
                ax.add_patch(FancyBboxPatch((x + 0.06, 4 - row + 0.08), 0.88, 0.84, boxstyle="round,pad=0,rounding_size=0.08",
                                            facecolor=col if on else "#f2f2f2", edgecolor="white", linewidth=1.5,
                                            hatch=hatch if on else None))
            if tag:
                ax.text(x + 0.5, -0.32, tag, ha="center", va="top", fontsize=7.5, color=INK, fontweight="bold")
            x += 1.0
        ax.text((x0 + x) / 2, 4.35, title, ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax.text((x0 + x) / 2, -0.85, foot, ha="center", va="top", fontsize=7.5, color=INK2, linespacing=1.3)
        x += 1.4
    ax.text(-0.15, 3.5, "layer 1 (top face)", ha="right", va="center", fontsize=7, color=INK2)
    ax.text(-0.15, 0.5, "layer 4 (bottom face)", ha="right", va="center", fontsize=7, color=INK2)
    ax.set_xlim(-0.1, x - 1.3)
    ax.set_ylim(-2.9, 4.9)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.text(0.02, -0.04, "Each column is one block of layers that turns together (coloured) about one axis. "
             "Turning the whole cube is free.", fontsize=7, color=INK2, va="top")

    labels = ["OBTM", "BT"]
    vals = [v["ob.diameter"], v["p1.diameter"]]
    bars = bx.barh([1, 0], vals, color=[BLUE, ORANGE], hatch=None, height=0.55, edgecolor="white", linewidth=1.5)
    for b, h in zip(bars, ["//", "\\\\"]):
        b.set_hatch(h)
    for y, val in zip([1, 0], vals):
        bx.text(val + 0.3, y, f"{val} moves", va="center", fontsize=8.5, color=INK)
    bx.set_yticks([1, 0], labels)
    bx.set_xlim(0, 15.5)
    bx.set_xlabel("moves needed for stage 1, worst case")
    bx.set_title("Stage 1 gets shorter", fontsize=9, fontweight="bold", loc="left")
    recessive(bx)
    save(fig, "exp_fig1_block_turns")
    plt.close(fig)


def fig2(v, plt):
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.2, 4.4), gridspec_kw={"height_ratios": [1.35, 1.6], "hspace": 0.45})
    segs = [("Stages 1 + 2", v["bound.s12"], BLUE, "//"), ("Stage 3", v["bound.s3j"], AQUA, ".."),
            ("Stage 4 (Rokicki et al. 2013)", v["bound.rokicki"], ORANGE, "\\\\")]
    left = 0
    for name, w, col, h in segs:
        ax.barh(0, w - 0.25, left=left + 0.125, height=0.6, color=col, hatch=h, edgecolor="white", linewidth=1.5)
        ax.text(left + w / 2, 0.52, f"{name}\n$\\leq${w} moves", ha="center", va="bottom", fontsize=8.5)
        left += w
    ax.text(left + 0.6, 0, f"= {v['bound.total']}", va="center", fontsize=12, fontweight="bold")
    ax.annotate(f"stage-1 depth $\\leq${v['p1.diameter'] - 1} ({v['p1.le9_pct']:.2f}% of classes):\nready-made tables\n"
                f"depth {v['p1.diameter']} ({v['p1.d10_pct']:.3f}%):\n"
                f"pigeonhole, {v['p1.diameter']} + {v['bound.s12'] - v['p1.diameter']}",
                xy=(v["bound.s12"] / 2, -0.3), xytext=(0.3, -0.75), fontsize=7.5, color=INK2, va="top",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2))
    ax.annotate(f"{v['s3.d15_raw']} hardest positions:\n{v['bound.s3']} $\\to$ {v['bound.s3j']} by a sideways step",
                xy=(v["bound.s12"] + v["bound.s3j"] / 2, -0.3), xytext=(v["bound.s12"] + 6.5, -0.75),
                fontsize=7.5, color=INK2, va="top", arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2))
    ax.set_xlim(0, 56)
    ax.set_ylim(-2.3, 1.4)
    ax.axis("off")
    ax.set_title("The four-stage plan: worst-case moves per stage", fontsize=9, fontweight="bold", loc="left")

    rows = [("All 4$\\times$4$\\times$4 positions", v["n444_positions"]),
            ("Stage 1: phase-1 classes", v["p1.classes"]),
            ("Stage 3: positions in its subgroup", v["s3.raw"]),
            ("Stage 4: 3$\\times$3$\\times$3 positions", v["b2.order"])]
    ys = list(range(len(rows)))[::-1]
    bars = bx.barh(ys, [math.log10(r[1]) for r in rows], color=BLUE, height=0.55, edgecolor="white", linewidth=1.5)
    for b in bars:
        b.set_hatch("//")
    for y, (name, n) in zip(ys, rows):
        bx.text(math.log10(n) + 0.6, y, sci(n), va="center", fontsize=8.5)
    bx.set_yticks(ys, [r[0] for r in rows])
    bx.set_xlim(0, 52)
    ticks = [0, 10, 20, 30, 40, 50]
    bx.set_xticks(ticks, ["1"] + [f"$10^{{{t}}}$" for t in ticks[1:]])
    bx.set_xlabel("number of states each stage must handle (logarithmic scale)")
    bx.set_title("Each stage searches a space small enough to finish exactly", fontsize=9, fontweight="bold",
                 loc="left")
    recessive(bx)
    save(fig, "exp_fig2_four_stages")
    plt.close(fig)


def fig3(v, plt):
    from matplotlib.patches import Rectangle
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1.0, 1.45], "wspace": 0.42})
    n = v["cuts_per_pairing"]
    side = int(round(math.sqrt(n)))
    assert side * side == n
    for i in range(n):
        r, c = divmod(i, side)
        hit = i == n - 1
        ax.add_patch(Rectangle((c + 0.1, side - 1 - r + 0.1), 0.8, 0.8, facecolor=ORANGE if hit else MUTED,
                               edgecolor=INK if hit else "none", linewidth=0.8 if hit else 0))
    ax.annotate("at least one\ncut is covered", xy=(side - 0.5, 0.5), xytext=(side - 9, -5.5), fontsize=7.5,
                ha="center", arrowprops=dict(arrowstyle="-", lw=0.7, color=INK))
    ax.set_xlim(-0.5, side + 0.5)
    ax.set_ylim(-15, side + 0.5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"(a) the pigeonhole: {n:,} cuts", fontsize=9, fontweight="bold", loc="left")
    ax.text(0, -7.6, f"grey: up to {v['ns.maxres']:,} cuts left uncovered\n(schematic). Each of the "
                     f"{v['d10.records']:,}\nhardest classes leaves $\\leq${v['ns.maxres']:,}.",
            fontsize=7, color=INK2, va="top")

    L = v["s3.layers_cells"]
    d = list(range(len(L)))
    cols = [BLUE] * (len(L) - 1) + [ORANGE]
    bars = bx.bar(d, [math.log10(x) for x in L], color=cols, width=0.72, edgecolor="white", linewidth=1.0)
    for b, c in zip(bars, cols):
        b.set_hatch("\\\\" if c == ORANGE else "//")
    bx.text(14.5, math.log10(L[14]) + 0.2, f"{L[14] / 1e9:.2f} billion\nat depth 14", ha="left", fontsize=7.5)
    bx.annotate(f"{v['s3.d15_raw']} positions\n({v['s3.d15_cells']} up to\nsymmetry);\none sideways\nstep brings\n"
                f"each to {v['bound.s3j']}", xy=(15.1, math.log10(L[15]) + 0.15),
                xytext=(16.9, 3.2), fontsize=7.2, ha="center", va="bottom",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=INK))
    bx.set_xticks(d[::3] + [15], [str(x) for x in d[::3]] + ["15"])
    ticks = [0, 3, 6, 9, 12]
    bx.set_yticks(ticks, ["1"] + [f"$10^{{{t}}}$" for t in ticks[1:]])
    bx.set_ylim(0, 12.6)
    bx.set_xlim(-0.7, 18.6)
    bx.set_xlabel("stage-3 moves needed (depth)")
    bx.set_ylabel("cells (log scale)")
    bx.set_title(f"(b) stage 3: {v['s3.d15_raw']} isolated hilltops", fontsize=9,
                 fontweight="bold", loc="left")
    recessive(bx, "y")
    save(fig, "exp_fig3_pigeonhole_and_56peaks")
    plt.close(fig)


def _inline(t):
    t = t.replace("\\", r"\textbackslash{}").replace("%", r"\%").replace("&", r"\&").replace("#", r"\#")
    t = re.sub(r"(\d(?:\.\d+)?)×10\^(\d+)", r"\1$\\times10^{\2}$", t)
    t = t.replace("×", r"$\times$").replace("°", r"$^\circ$").replace("≤", r"$\le$")
    t = re.sub(r'"([^"]*)"', r"``\1''", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"\\textbf{\1}", t)
    t = re.sub(r"\*([^*]+)\*", r"\\emph{\1}", t)
    return t


def md_to_tex(md):
    """Convert the restricted markdown of paper/explainer/bt50_explainer.md (title, sections, paragraphs, quote,
    bullet and numbered lists, figures with a following bold caption paragraph) into a standalone article."""
    blocks = [b.strip("\n") for b in re.split(r"\n\s*\n", md) if b.strip()]
    out = [r"\documentclass[11pt]{article}", r"\usepackage[margin=1.1in]{geometry}", r"\usepackage{graphicx}",
           r"\usepackage[section]{placeins}", r"\usepackage[hidelinks]{hyperref}", r"\usepackage{parskip}",
           r"% generated by scripts/e022_make_explainer_figs.py --tex from paper/explainer/bt50_explainer.md"]
    i = 0
    while i < len(blocks):
        b = blocks[i]
        if b.startswith("# "):
            out += [r"\title{" + _inline(b[2:]) + "}", r"\date{}", r"\begin{document}", r"\maketitle"]
        elif b.startswith("## "):
            out.append(r"\section*{" + _inline(b[3:]) + "}")
        elif b.startswith("!["):
            m = re.match(r"!\[[^]]*\]\(figs/([\w]+)\.png\)", b)
            cap = blocks[i + 1]
            cap = re.sub(r"^\*\*Figure \d+\.\*\*\s*", "", cap)
            out += [r"\begin{figure}[ht]", r"\centering", r"\includegraphics[width=\textwidth]{figs/" + m.group(1)
                    + ".pdf}", r"\caption{" + _inline(" ".join(cap.split())) + "}", r"\end{figure}"]
            i += 1
        elif b.startswith("> "):
            out += [r"\begin{quote}", _inline(" ".join(ln[2:] for ln in b.splitlines())), r"\end{quote}"]
        elif b.startswith("* ") or re.match(r"\d+\. ", b):
            env = "itemize" if b.startswith("* ") else "enumerate"
            items = re.split(r"\n(?=\* |\d+\. )", b)
            out.append(r"\begin{" + env + "}")
            out += [r"\item " + _inline(" ".join(re.sub(r"^(\* |\d+\. )", "", it).split())) for it in items]
            out.append(r"\end{" + env + "}")
        elif b.startswith("*") and b.endswith("*") and not b.startswith("**"):
            out.append(r"\begin{center}" + _inline(" ".join(b.split())) + r"\end{center}")
        else:
            out.append(_inline(" ".join(b.split())))
        out.append("")
        i += 1
    out.append(r"\end{document}")
    return "\n".join(out) + "\n"


def allowed_numbers(v):
    ok = set()
    for k, x in v.items():
        if k == "sources":
            continue
        for y in (x if isinstance(x, list) else [x]):
            if isinstance(y, list):
                y = y[1]
            if isinstance(y, float):
                ok |= {f"{y:.2f}", f"{y:.3f}", f"{y:.1f}"}
            else:
                ok |= {str(y), f"{y:,}"}
    for k in ("n444_positions", "p1.classes", "s3.raw", "b2.order"):
        ok.add(str(int(math.floor(math.log10(v[k])))))      # printed exponents
    ok |= {"90", "180", "270", "27"}                          # turn angles; journal volume of the 2013 citation
    ok |= {f"{v['n444_positions']:.2e}".split("e")[0], f"{v['p1.classes']:.2e}".split("e")[0],
           f"{v['s3.raw']:.2e}".split("e")[0], f"{v['b2.order']:.2e}".split("e")[0], f"{v['s3.d14'] / 1e9:.2f}"}
    return ok


def check(v):
    ok = allowed_numbers(v)
    bad = []
    for name in ("bt50_explainer.md", "bt50_explainer.tex"):
        txt = open(os.path.join(ROOT, "paper", "explainer", name)).read()
        txt = re.sub(r"%.*", "", txt) if name.endswith(".tex") else txt
        txt = re.sub(r"\\(?:includegraphics|label|ref|cite|input|usepackage|documentclass)(?:\[[^]]*\])?\{[^}]*\}", "",
                     txt)
        txt = re.sub(r"exp_fig\d_\w+|\]\([^)]*\)|\[[^]]*cm\]|\{[^}]*(?:in|pt|cm)\}", "", txt)
        txt = txt.replace("{,}", ",")
        for m in re.finditer(r"(?<![\w.])\d[\d,]*(?:\.\d+)?", txt):
            tok = m.group(0).rstrip(",.")
            if tok in ok or (tok.isdigit() and int(tok) <= 20) or re.fullmatch(r"(19|20)\d\d", tok) \
                    or tok in {"3", "4", "6", "9", "10", "12", "18", "24", "48", "100"}:
                continue
            bad.append((name, tok, txt[max(0, m.start() - 40): m.end() + 20].replace("\n", " ")))
    tex = open(os.path.join(ROOT, "paper", "explainer", "bt50_explainer.tex")).read()
    body = re.sub(r"(?<!\\)%.*", "", tex)
    lint = []
    if body.count("{") != body.count("}"):
        lint.append("unbalanced braces")
    if body.count("$") % 2:
        lint.append("odd number of $")
    envs = re.findall(r"\\(begin|end)\{(\w+)\}", body)
    stack = []
    for kind, env in envs:
        if kind == "begin":
            stack.append(env)
        elif not stack or stack.pop() != env:
            lint.append(f"environment mismatch at {env}")
    if stack:
        lint.append(f"unclosed {stack}")
    for g in re.findall(r"\\includegraphics(?:\[[^]]*\])?\{([^}]*)\}", body):
        if not os.path.exists(os.path.join(ROOT, "paper", "explainer", g)):
            lint.append(f"missing figure {g}")
    text = re.sub(r"\$[^$]*\$|\\includegraphics(?:\[[^]]*\])?\{[^}]*\}", "", body)
    for ch in "_^×≤°":
        if ch in text:
            lint.append(f"raw {ch!r} outside math")
    bad += [("lint", x, "") for x in lint]
    print(json.dumps({"unsourced_numbers": len(bad) - len(lint), "lint_errors": lint, "words_md": len(
        open(os.path.join(ROOT, "paper", "explainer", "bt50_explainer.md")).read().split()),
        "figures": len(re.findall(r"\\includegraphics", body)), "compiled": False,
        "examples": bad[:20], "status": "PASS" if not bad else "FAIL"}))
    return 0 if not bad else 1


def main():
    v = values()
    if "--tex" in sys.argv:
        d = os.path.join(ROOT, "paper", "explainer")
        open(os.path.join(d, "bt50_explainer.tex"), "w").write(md_to_tex(open(os.path.join(d, "bt50_explainer.md")).read()))
        print(json.dumps({"out": "paper/explainer/bt50_explainer.tex"}))
        return 0
    if "--check" in sys.argv:
        return check(v)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style(plt)
    fig1(v, plt)
    fig2(v, plt)
    fig3(v, plt)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(v, open(OUT, "w"), indent=1, default=str)
    print(json.dumps({"figs": sorted(os.listdir(FIGDIR)), "values": "results/E022/explainer_values.json"}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
