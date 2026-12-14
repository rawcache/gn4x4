"""E018-B: render paper/src/bt50_paper.tex.in -> paper/bt50_paper.tex.

* @@key@@             -> \\dv{key}{<value formatted by scripts/e018_paper_values.py>}
* @@TABLE:name@@      -> a complete table environment whose every number is a \\dv cell
No number is typed by hand: all come from results/E012..E017 through the registry."""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e018_paper_values as V  # noqa: E402

ROOT = V.ROOT
CODES = V.CODES


def dv(key):
    return r"\dv{" + key + "}{" + V.render(key) + "}"


def table(caption, label, spec, head, rows, size=None, pos="ht"):
    # caption first (normal size, above the tabular), then the optional table-body size switch
    out = [r"\begin{table}[" + pos + "]", r"\centering", r"\caption{" + caption + r"}\label{" + label + "}"]
    if size:
        out.append(size)
    out += [r"\begin{tabular}{" + spec + "}", r"\toprule", head + r" \\", r"\midrule"]
    out += [r + r" \\" for r in rows]
    out += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    return "\n".join(out)


def t_phase1():
    rows = []
    for d in range(13):
        bt = f"{dv(f'p1.L{d}.classes')} & {dv(f'p1.L{d}.raw')}" if d <= 10 else r"-- & --"
        rows.append(f"{d} & {bt} & {dv(f'ob.L{d}.classes')}")
    rows.append(r"\midrule total & " + dv("p1.classes") + " & " + dv("p1.raw") + " & " + dv("p1.classes"))
    return table(r"Exact phase-1 layers. $\BT$: classes and raw states per depth; outer-block metric: classes per depth.",
                 "tab:phase1", "rrrr", r"$d$ & $\BT$ classes & $\BT$ raw states & OBTM classes", rows, r"\small")


def t_good():
    head = r"$b$ & " + " & ".join(f"$c={c}$" for c in CODES)
    rows = [f"{b} & " + " & ".join(dv(f"good.{b}.{c}") for c in CODES) for b in range(8)]
    return table(r"Sizes $|\Good_b(c)|$ of the stage-2 coverage tables (canonical masks, out of " + dv("p2.masks")
                 + r"). Rows 0--6 by two independent searches, row 7 by exact one-step extraction.",
                 "tab:good", "r" + "r" * 6, head, rows, r"\small")


def t_b7():
    head = (r"$c$ & $|\Good_7(c)|$ & residual & core & rounds & peeling & search bit 0 & search bit 1")
    rows = [f"{c} & {dv(f'good.7.{c}')} & {dv(f'b7.{c}.res')} & {dv(f'b7.{c}.core')} & {dv(f'b7.{c}.rounds')} & "
            f"{dv(f'b7.{c}.pc')} & {dv(f'b7.{c}.ind0')} & {dv(f'b7.{c}.ind1')}" for c in CODES]
    return table(r"Proof of $B_7(c)=\emptyset$ by two solvers. Peeling: double-exchange core peeling, UNSAT\_PC when the "
                 r"core has fewer than 1{,}024 masks. Search: independent exhaustive uncovered-pairing search.",
                 "tab:b7", "rrrrrlll", head, rows, r"\footnotesize")


def t_stage3():
    rows = [f"{d} & {dv(f's3.L{d}.cells')} & {dv(f's3.L{d}.raw')}" for d in range(16)]
    rows.append(r"\midrule total & " + dv("s3.cells") + " & " + dv("s3.raw"))
    return table(r"$\BT$ stage-3 layers in $\Hthree$: cells under $D_{4h}$ and raw states. Both independent searches "
                 r"produce this table, and it equals Byun's published distribution at every depth.",
                 "tab:stage3", "rrr", r"$d$ & cells & raw states", rows, r"\small")


TCB_NAMES = [("C0", "sticker model (moves, symmetries, collapse)"), ("C1", "phase-1 index (r54) audit"),
             ("C2", "literal targets and finish frames"), ("C3", "phase-1 depth table"),
             ("C4", r"stage-2 tables $\Good_0,\dots,\Good_7$"), ("C5", "Lemmas L, 2, P1, P3, P4 and transport"),
             ("C6", r"$B_7(c)=\emptyset$"), ("C7", "depth-10 certificates"), ("C8", "Bridge 1"),
             ("C9", r"stage-3 key and domain $\Ethree$"), ("C10", "stage-3 layer counts"),
             ("C11", "56 strict maxima"), ("C12", "junction (Lemma J and replay)"), ("C13", "Bridge 2 (Lemma B2*)"),
             ("R", r"$3\times3\times3$ diameter 20~\cite{rokicki2013}")]


def t_tcb():
    rows = [f"{cid} & {name} & {dv('tcb.' + cid)}" for cid, name in TCB_NAMES]
    return table("Trusted computing base: components and verification labels (automated audit).", "tab:tcb", "llr",
                 r"ID & component & label", rows, r"\small")


def t_compute():
    work = [("E012", r"$\BT$ phase-1 table, stage-2 tables, Lemma J"), ("E013", "depth-10 certificates and verifier"),
            ("E014", r"$\Good_7$, $B_7=\emptyset$, Lemma 2 checks"), ("E016", "first stage-3 search, IDA*, junction"),
            ("E017", "model, audits, second stage-3 search, re-verification")]
    rows = [f"{s} & {w} & {dv(f'cpu.{s}.h')} & {dv(f'cpu.{s}.rss')}" for s, w in work]
    rows.append(r"\midrule total & & " + dv("cpu.total.h") + " & ")
    return table("Recorded compute by work package (CPU time is user plus system time from the guard ledgers). "
                 "CPU-hours and peak RSS are rounded to one decimal place; the total is rounded from the unrounded "
                 "sum, so the rounded rows need not add up to it exactly.",
                 "tab:compute", "llrr", r"package & content & CPU-h & peak RSS (GiB)", rows, r"\small")


def t_hashes():
    items = [("sha.certs", r"depth-10 certificates \texttt{bt10\_certs.bin} (" + dv("d10.cert_bytes") + " bytes)"),
             ("sha.nib", r"phase-1 depth table \texttt{bt\_r54\_depth.nib}"),
             ("sha.maxids", r"depth-10 class ids \texttt{bt\_max\_layer\_ids.bin}"),
             ("sha.p2bt", r"$\MoveTwo$ tables derived from the sticker model")]
    items += [(f"sha.g6.{c}", r"$\Good_6(" + str(c) + ")$") for c in CODES]
    items += [(f"sha.g7.{c}", r"$\Good_7(" + str(c) + ")$") for c in CODES]
    items.append(("sha.keys56", "the " + dv("keys56.n") + r" depth-15 keys (canonical JSON, see text)"))
    rows = [f"{desc} & {dv(k)}" for k, desc in items]
    t = table("SHA-256 of the load-bearing artifacts.", "tab:hashes", r"p{0.42\textwidth}p{0.5\textwidth}",
              r"artifact & SHA-256", rows, r"\footnotesize", pos="ht")
    note = (r"The key hash is taken over \texttt{json.dumps} of the sorted list of the " + dv("keys56.n")
            + r" keys $[\psi_0,\dots,\psi_{11},ud,fb,rl,\mathit{bit}]$ with separators \texttt{(\textquotesingle,"
              r"\textquotesingle,\textquotesingle:\textquotesingle)}.")
    return t + "\n\n" + note


TABLES = {"phase1": t_phase1, "good": t_good, "b7": t_b7, "stage3": t_stage3, "tcb": t_tcb, "compute": t_compute,
          "hashes": t_hashes}


def render(src):
    s = re.sub(r"^@@TABLE:(\w+)@@$", lambda m: TABLES[m.group(1)](), src, flags=re.M)
    s = re.sub(r"@@([A-Za-z0-9_.]+)@@", lambda m: dv(m.group(1)), s)
    assert "@@" not in s, s[s.index("@@") - 80: s.index("@@") + 80]
    return s


if __name__ == "__main__":
    src = open(os.path.join(ROOT, "paper/src/bt50_paper.tex.in")).read()
    out = os.path.join(ROOT, "paper/bt50_paper.tex")
    tex = render(src)
    open(out, "w").write(tex)
    print(json.dumps({"out": "paper/bt50_paper.tex", "dv_tags": tex.count(r"\dv{"), "bytes": len(tex)}))
