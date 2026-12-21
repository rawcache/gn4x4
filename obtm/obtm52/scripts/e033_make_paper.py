"""E033-1: render paper/src/obtm52_paper.tex.in -> paper/obtm52_paper.tex (mirrors scripts/e018_make_paper.py).

* @@key@@             -> \\dv{key}{<value formatted by scripts/e033_paper_values.py>}
* @@TABLE:name@@      -> a complete booktabs table whose every number is a \\dv cell
No number is typed by hand: all come from results/E012..E032 through the registry.
Usage: python3 -I scripts/e033_make_paper.py"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e033_paper_values as V  # noqa: E402

ROOT = V.ROOT


def dv(key):
    return r"\dv{" + key + "}{" + V.render(key) + "}"


def table(caption, label, spec, head, rows, size=None, pos="ht"):
    out = [r"\begin{table}[" + pos + "]", r"\centering", r"\caption{" + caption + r"}\label{" + label + "}"]
    if size:
        out.append(size)
    out += [r"\begin{tabular}{" + spec + "}", r"\toprule", head + r" \\", r"\midrule"]
    out += [r + r" \\" for r in rows]
    out += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    return "\n".join(out)


def t_phase1():
    rows = [f"{d} & {dv(f'p1.L{d}.classes')} & {dv(f'p1.L{d}.raw')}" for d in range(13)]
    rows.append(r"\midrule total & " + dv("p1.classes") + " & " + dv("p1.raw"))
    return table(r"Exact OBTM phase-1 layers on the $r54$ quotient: symmetry classes and raw states per depth. The "
                 r"histogram equals the published one at every depth.", "tab:phase1", "rrr",
                 r"$d$ & classes & raw states", rows, r"\small")


D11_ROWS = [("CLOSED_C46_ONLY", "dual", "code 46", r"other code-46 11-move words only (B-set lookups)"),
            ("CLOSED_11_MIXED", "dual", "code 46", r"also 11-move words of other codes (cut tests)"),
            ("CLOSED_12_SS5", "dual", "code 46", r"also 12-move $\SSf$ words"),
            ("CLOSED_C18_ONLY", "dual", "code 18/56", r"other code-18/56 11-move words only"),
            ("CLOSED_18_MIXED", "dual", "code 18/56", r"also 11-move words of other codes"),
            ("CLOSED_18_SS5", "dual", "code 18/56", r"also 12-move $\SSf$ words")]


def t_d11():
    rows = [r"\texttt{" + s.replace("CLOSED_", "").replace("_", r"\_") + "} & " + kind + " & " + anc + " & " + desc
            + " & " + dv(f"d11.st.{s}") for s, kind, anc, desc in D11_ROWS]
    rows.append(r"\midrule dual total & & & & " + dv("d11.dual"))
    rows.append(r"\texttt{PEEL} & residual & -- & core peeling of the residual bitset & " + dv("d11.peel"))
    rows.append(r"\texttt{PIG} & residual & -- & residual of at most 1,023 masks & " + dv("d11.pig"))
    rows.append(r"\midrule residual total (\texttt{FALLBACK\_RESIDUAL}) & & & & " + dv("d11.st.FALLBACK_RESIDUAL"))
    rows.append(r"layer & & & & " + dv("d11.classes"))
    return table(r"Exact census of the depth-11 certificates. Every row was verified by an independent checker; the census "
                 r"finds " + dv("d11.zero") + r" missing, extra, duplicate, open or rejected rows.", "tab:d11",
                 "lllp{0.38\\textwidth}r", r"status & type & anchor & kills used & classes", rows, r"\small")


def t_d11cpu():
    st = [("produce_dual", "dual producer"), ("produce_residual", "residual producer"),
          ("verify_dual", "independent dual verifier"), ("verify_residual", "residual verifier")]
    rows = [f"{name} & {dv(f'd11.cpu.{k}')}" for k, name in st]
    rows.append(r"\midrule total & " + dv("d11.cpu.total"))
    return table("CPU time of the depth-11 production by step, summed over the " + dv("d11.chunks")
                 + " chunks of the production ledger (CPU-hours, rounded; the total is rounded from the unrounded sum).",
                 "tab:d11cpu", "lr", r"step & CPU-h", rows, r"\small")


def t_stage3():
    rows = [f"{d} & {dv(f's3.L{d}.cells')} & {dv(f's3.L{d}.raw')}" for d in range(17)]
    rows.append(r"\midrule total & " + dv("s3.cells") + " & " + dv("s3.raw"))
    return table(r"OBTM stage-3 layers in $\Hthree$: cells under $D_{4h}$ and raw states. Both independent searches "
                 r"produce this table, and it equals the published distribution at every depth; depth "
                 + dv("bound.s3all") + r" is $\Bsix$.", "tab:stage3", "rrr", r"$d$ & cells & raw states", rows, r"\small")


def t_switch():
    rows = [r"$\SSf$ (depths 11, 12) & " + dv("sw5.masks") + " & " + dv("sw5.safe") + " / " + dv("sw5.switch") + " / "
            + dv("sw5.und") + r" & COMPLETE",
            r"$\SSc$, admitted layer 6 (depth 11, depth-1 closures) & " + dv("e36.sw6.masks") + " & " + dv("e36.sw6.safe")
            + " / " + dv("e36.sw6.switch") + " / " + dv("e36.sw6.und") + r" & COMPLETE",
            r"$\SWs$, code 0, used layer 7 (depth-1 closures) & " + dv("e36.sw7.masks") + " & " + dv("e36.sw7.safe")
            + " / " + dv("e36.sw7.switch") + " / " + dv("e36.sw7.und") + r" & COMPLETE"]
    rag = r">{\raggedright\arraybackslash}"
    return table(r"Independent re-check of the switch-safe verdicts (SAFE / SWITCH\_SAFE / UNDISCHARGED). Every re-checked "
                 r"verdict and survivor count equals the production record, every recorded witness was replayed, and "
                 r"the family files were rebuilt exactly. $\SSf$ includes its UNDISCHARGED masks; for $\SSc$ and $\SWs$ "
                 r"the re-check covers every admitted mask.",
                 "tab:switch", rag + r"p{0.42\textwidth}rll", r"family (used at) & masks re-checked & verdicts & coverage",
                 rows, r"\small")


def t_composition():
    rows = [r"0--10 & " + dv("gc.stratum0.classes") + r" & descent to depth 1, closed families (Prop.~\ref{prop:d010}) & "
            + dv("tcb.O5"),
            r"11 & " + dv("gc.stratum1.classes") + r" & dual or residual certificates (Thm.~\ref{thm:d11}) & "
            + dv("tcb.O8"),
            r"12 & " + dv("gc.stratum2.classes") + r" & PIG or PEEL at $12+5$ (Thm.~\ref{thm:d12}) & " + dv("tcb.O9"),
            r"\midrule all & " + dv("gc.strata_sum") + r" & $=$ all phase-1 classes & "]
    return table(r"Global composition: phase-1 strata, each closed for its class representatives at stage-1+2 length at "
                 r"most " + dv("bound.s12") + r" (outside $\Bsix$ at length " + dv("bound.s12")
                 + r") and extended to every position by Theorem~\ref{thm:good17}.",
                 "tab:composition", "lrp{0.42\\textwidth}l", r"stratum & classes & certificate & label", rows, r"\small")


# (id, component, second-implementation coverage); every number in the coverage text is a \dv cell
def tcb_rows():
    return [
        ("O0", "sticker model, symmetries, collapse", "full: unique colour-preserving model bijection"),
        ("O1", r"$r54$ phase-1 index", r"full: own orbit enumeration of " + dv("r54.raw_enum") + " raw states"),
        ("O2", "OBTM phase-1 depth table", r"full re-check of descent (same algorithm, three runs, the last with the "
         r"hardened build) and an independent census"),
        ("O3", "18 targets and frames (G4OBTM1)", r"full: family inputs rebuilt byte for byte"),
        ("O4", r"stage-2 tables $\Good_{0..7}$ of $\Ob$", r"full: a clean-room generator reproduces all "
         + dv("e36.s2.layers") + r" layers (0--7, six codes) bit for bit"),
        ("O5", "depth 0--10 composition (PO-13c)", r"full: second C++ peeler and Python replay of every removal"),
        ("O6", r"$\Bsix$-safe families", r"full: $\SSf$ (" + dv("sw5.masks") + r" masks), $\SSc$ ("
         + dv("e36.sw6.masks") + r") and $\SWs$ (" + dv("e36.sw7.masks") + r" masks), families rebuilt"),
        ("O7", r"switch rule (Lemma~\ref{lem:ss})", r"proof; two forms, one per implementation, equal by step 4; "
         r"regression on " + dv("ss.cases") + " state pairs"),
        ("O8", "depth 11 (PO-13b)", r"full: independent verifier on every row; extra Python replay of "
         + dv("d11.py_rows") + " rows"),
        ("O9", "depth 12 (PO-13e)", r"full: independent checker on every row (re-run with the hardened build); "
         r"extra Python replay of " + dv("d12.py") + " rows"),
        ("O10", "Bridge 1 (B1a restated, B1b, B1c)", r"proof; facts F20--F26 checked by two programs; "
         r"end-to-end test of " + dv("e36.e2e.n") + " scrambles"),
        ("O11", r"stage 3 and $\Bsix$", r"full: second exhaustive search, $\Bsix$ equal as sets"),
        ("O12", "Bridge 2 (B2*)", r"proof; Schreier--Sims check of the predicate; F24--F26 checked by two programs"),
        ("O13", r"PO-13d, class transport (Thm.~\ref{thm:transport}, Cor.~\ref{cor:t11}, Lemma~\ref{lem:d})",
         r"proof; finite hypotheses exhaustive (O15); coverage form re-derived (App.~\ref{app:t1r})"),
        ("O14", r"PO-15b, non-shortest words (Cor.~\ref{cor:t12})", r"proof; no further hypothesis"),
        ("O15", r"finite facts F1--F19 (Tables~\ref{tab:facts_t1} and~\ref{tab:facts_cov})",
         r"full: second clean-room program (no shared code), " + dv("e35.agree") + "/" + dv("e35.agree")
         + " compared fields equal, " + dv("e35.mismatch") + " mismatches"),
        ("R", r"PO-9, $3\times3\times3$ diameter 20~\cite{rokicki2013}", "none: cited"),
    ]


def t_tcb():
    rows = [f"{cid} & {name} & {dv('tcb.' + cid)} & {cov}" for cid, name, cov in tcb_rows()]
    rows = rows[:1] + [r"\addlinespace[2pt]" + r for r in rows[1:]]      # air between the multi-line rows
    rag = r">{\raggedright\arraybackslash}"
    return table(r"Trusted computing base: components, labels (automated audit) and the coverage of the second "
                 r"implementation.", "tab:tcb", r"l" + rag + r"p{0.3\textwidth}" + rag + r"p{0.2\textwidth}" + rag
                 + r"p{0.38\textwidth}",
                 r"ID & component & label & second implementation", rows, r"\footnotesize")


WORK = [("E015", "phase-1 table and early OBTM experiments"), ("E019", "first stage-3 search"),
        ("E020", r"$\Ob$ stage-2 tables, safe families"), ("E021", "depth-1 and depth-2 families"),
        ("E022", "switch-safe families, peelers"), ("E023", "switch stream, depth-1 closure"),
        ("E024", "depth 0--10 composition, peel certificates"), ("E025", "SwitchShift replays, depth-12 oracle"),
        ("E026", r"$\SSf$"), ("E027", r"$\SSc$, B-set enumerator"), ("E028", "clean targets, dual anchor"),
        ("E029", "depth 12, fast dual"), ("E030", r"secondary anchor $B(18,0)$, residual certificates"),
        ("E031", "depth-11 production and audits"), ("E032", "hardening, second stage-3 search, re-checks"),
        ("E035", "audit hardening, clean-room transport checker (re-timed)"),
        ("E036", r"clean-room stage-2, switch and Appendix~C re-checks")]


def t_compute():
    assert [s for s, _ in WORK] == V.SESSIONS
    rows = [f"{s} & {w} & {dv(f'cpu.{s}.h')} & {dv(f'cpu.{s}.rss')}" for s, w in WORK]
    rows.append(r"\midrule total & & " + dv("cpu.total.h") + " & ")
    return table("Recorded compute by session (CPU time per job is the larger of user plus system time and the guard's "
                 "live measurement). CPU-hours and peak RSS are rounded to one decimal place; the total is rounded from the "
                 "unrounded sum.", "tab:compute", "llrr", r"session & content & CPU-h & peak RSS (GiB)", rows, r"\small")


def t_hashes():
    items = [("sha.nib", r"phase-1 table \texttt{obtm\_r54\_depth.nib} (" + dv("p1.table_bytes")
              + r" bytes; rebuilt, not deposited)"),
             ("sha.targets", r"target table G4OBTM1 (" + dv("tg.bytes") + " bytes)"),
             ("b46.sha0", r"$B(46,0)$, " + dv("b46.p0") + " pairings"),
             ("b46.sha1", r"$B(46,1)$, " + dv("b46.p1") + " pairings"),
             ("b18.sha0", r"$B(18,0)$, " + dv("b18.p0") + " pairings"),
             ("b18.sha1", r"$B(18,1)$, " + dv("b18.p1") + " pairings"),
             ("sha.ss6_46", r"$\SSc(46)$, " + dv("b46.family") + " masks"),
             ("sha.ss6_18", r"$\SSc(18)$, " + dv("b18.family") + " masks"),
             ("d11.ledger_sha", r"depth-11 production ledger (" + dv("d11.ledger_lines") + " chunks)"),
             ("s3.b16_sha", r"$\Bsix$ cell list of the second stage-3 search (" + dv("s3.b16_bytes")
              + r" bytes; rebuilt, not deposited)"),
             ("s3.e19_b16_sha", r"$\Bsix$ cell file of the first stage-3 search (rebuilt, not deposited)")]
    rows = [f"{desc} & {dv(k)}" for k, desc in items]
    return table("SHA-256 of the load-bearing artifacts.", "tab:hashes",
                 r">{\raggedright\arraybackslash}p{0.42\textwidth}p{0.5\textwidth}",
                 r"artifact & SHA-256", rows, r"\footnotesize")


TABLES = {"phase1": t_phase1, "d11": t_d11, "d11cpu": t_d11cpu, "stage3": t_stage3, "switch": t_switch,
          "composition": t_composition, "tcb": t_tcb, "compute": t_compute, "hashes": t_hashes}


def render(src):
    s = re.sub(r"^@@TABLE:(\w+)@@$", lambda m: TABLES[m.group(1)](), src, flags=re.M)
    s = re.sub(r"@@([A-Za-z0-9_.]+)@@", lambda m: dv(m.group(1)), s)
    assert "@@" not in s, s[s.index("@@") - 80: s.index("@@") + 80]
    # every tabular is capped at the line width (no table runs into the margin)
    s = re.sub(r"\\begin\{tabular\}", lambda m: r"\begin{adjustbox}{max width=\linewidth}" + m.group(0), s)
    s = s.replace(r"\end{tabular}", r"\end{tabular}\end{adjustbox}")
    return s


if __name__ == "__main__":
    src = open(os.path.join(ROOT, "paper/src/obtm52_paper.tex.in")).read()
    out = os.path.join(ROOT, "paper/obtm52_paper.tex")
    tex = render(src)
    open(out, "w").write(tex)
    print(json.dumps({"out": "paper/obtm52_paper.tex", "dv_tags": tex.count(r"\dv{"), "bytes": len(tex)}))
