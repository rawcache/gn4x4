"""E018-B: static LaTeX checks for paper/bt50_paper.tex when no TeX engine is installed (none is on this machine).

Checks: ASCII only; balanced braces (unescaped) and brackets of \\begin/\\end environments; balanced inline math ($)
per paragraph and \\[ \\] pairs; every \\ref/\\eqref has a \\label and labels are unique; every \\cite key exists in
the .bib and every .bib entry is balanced; every \\includegraphics file exists; no raw _ ^ & # outside math / tabular /
macro arguments that take them; table column counts equal the tabular spec; \\dv has two arguments; a rough page
estimate (words / 500 + floats / 2), reported as an ESTIMATE only.
Usage: python3 -I scripts/e018_lint_tex.py [paper/bt50_paper.tex] [results/E018/latex_lint.json]"""
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def strip_comments(tex):
    return "\n".join(re.sub(r"(?<!\\)%.*", "", line) for line in tex.split("\n"))


def main(path, out):
    raw = open(path, encoding="utf-8").read()
    errs = []
    bad = [(i + 1, l) for i, l in enumerate(raw.split("\n")) if any(ord(c) > 127 for c in l)]
    errs += [f"non-ASCII on line {n}" for n, _ in bad]
    tex = strip_comments(raw)
    # braces
    depth = 0
    for i, c in enumerate(tex):
        if c in "{}" and (i == 0 or tex[i - 1] != "\\"):
            depth += 1 if c == "{" else -1
            if depth < 0:
                errs.append(f"unbalanced }} at line {tex.count(chr(10), 0, i) + 1}")
                depth = 0
    if depth:
        errs.append(f"{depth} unclosed {{")
    # environments
    stack = []
    for m in re.finditer(r"\\(begin|end)\{([^}]*)\}", tex):
        if m.group(1) == "begin":
            stack.append((m.group(2), tex.count("\n", 0, m.start()) + 1))
        elif not stack or stack[-1][0] != m.group(2):
            errs.append(f"\\end{{{m.group(2)}}} line {tex.count(chr(10), 0, m.start()) + 1} does not match {stack[-1:]}")
        else:
            stack.pop()
    errs += [f"unclosed environment {e} from line {n}" for e, n in stack]
    # math
    for k, para in enumerate(re.split(r"\n\s*\n", tex)):
        p2 = re.sub(r"\\\$", "", para)
        if p2.count("$") % 2:
            errs.append(f"odd number of $ in paragraph {k}: {para.strip()[:70]!r}")
    if len(re.findall(r"(?<!\\)\\\[", tex)) != len(re.findall(r"(?<!\\)\\\]", tex)):
        errs.append("unbalanced \\[ \\]")
    # refs / labels
    labels = re.findall(r"\\label\{([^}]*)\}", tex)
    dup = {l for l in labels if labels.count(l) > 1}
    errs += [f"duplicate label {l}" for l in dup]
    for r in re.findall(r"\\(?:ref|eqref)\{([^}]*)\}", tex):
        if r not in labels:
            errs.append(f"undefined ref {r}")
    # citations
    bibp = os.path.join(os.path.dirname(path), re.search(r"\\bibliography\{([^}]*)\}", tex).group(1) + ".bib")
    bib = open(bibp, encoding="utf-8").read()
    if any(ord(c) > 127 for c in bib):
        errs.append("non-ASCII in .bib")
    bkeys = re.findall(r"@\w+\{([^,]+),", bib)
    for entry in re.split(r"\n(?=@)", bib):
        e = "\n".join(l for l in entry.split("\n") if not l.lstrip().startswith("%"))
        if e.count("{") != e.count("}"):
            errs.append(f"unbalanced braces in bib entry {e[:40]!r}")
    cites = set()
    for c in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex):
        cites |= {x.strip() for x in c.split(",")}
    errs += [f"undefined citation {c}" for c in sorted(cites - set(bkeys))]
    unused = sorted(set(bkeys) - cites)
    # graphics
    for g in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex):
        if not os.path.exists(os.path.join(os.path.dirname(path), g)):
            errs.append(f"missing figure {g}")
    # special characters outside math and macro arguments
    body = tex[tex.index(r"\begin{document}"):]
    body = re.sub(r"\\(label|ref|cite|includegraphics|url|bibliography|bibliographystyle)(\[[^\]]*\])?\{[^}]*\}", " ", body)
    body = re.sub(r"\\dv\{[^}]*\}", r"\\dv", body)
    nomath = re.sub(r"\$[^$]*\$", " ", body)
    nomath = re.sub(r"\\\[.*?\\\]", " ", nomath, flags=re.S)
    nomath = re.sub(r"\\begin\{(align\*?|equation\*?)\}.*?\\end\{\1\}", " ", nomath, flags=re.S)
    for ch in "_^#":
        for m in re.finditer(r"(?<!\\)" + re.escape(ch), nomath):
            errs.append(f"raw {ch} outside math near {nomath[max(0, m.start() - 30):m.start() + 10]!r}")
    no_tab = re.sub(r"\\begin\{tabular\}.*?\\end\{tabular\}", " ", nomath, flags=re.S)
    for m in re.finditer(r"(?<!\\)&", no_tab):
        errs.append(f"raw & outside tabular near {no_tab[max(0, m.start() - 30):m.start() + 10]!r}")
    # tabular column counts
    ntab = 0
    for m in re.finditer(r"\\begin\{tabular\}\{(.*?)\}\n(.*?)\\end\{tabular\}", tex, flags=re.S):
        ntab += 1
        spec = re.sub(r"\{[^}]*\}", "", m.group(1))
        ncol = len(re.findall(r"[lcrp]", spec))
        for row in m.group(2).split(r"\\"):
            row = re.sub(r"\\(toprule|midrule|bottomrule)", "", row).strip()
            if not row:
                continue
            k = len(re.findall(r"(?<!\\)&", row)) + 1
            if k != ncol:
                errs.append(f"tabular row with {k} cells, spec has {ncol}: {row[:60]!r}")
    # \dv arity
    for m in re.finditer(r"\\dv\{[^}]*\}(.)", tex):
        if m.group(1) != "{" and "newcommand" not in tex[max(0, m.start() - 15):m.start()]:
            errs.append("\\dv without value argument")
    words = len(re.findall(r"[A-Za-z]{2,}", re.sub(r"\\[A-Za-z]+", " ", body)))
    floats = len(re.findall(r"\\begin\{(table|figure)\}", body))
    est = round(words / 500 + floats * 0.45 + 1, 1)
    res = {"tex": os.path.relpath(path, ROOT), "errors": errs, "error_count": len(errs), "labels": len(labels),
           "citations": sorted(cites), "unused_bib_entries": unused, "tabulars": ntab, "floats": floats,
           "words_estimate": words, "page_estimate_UNCOMPILED": est,
           "tex_engine": "none installed (pdflatex/latexmk/tectonic/xelatex/lualatex not found)",
           "status": "PASS" if not errs else "FAIL"}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("error_count", "labels", "tabulars", "floats", "words_estimate",
                                          "page_estimate_UNCOMPILED", "status")}))
    for e in errs[:25]:
        print("ERR", e)
    return 0 if not errs else 1


if __name__ == "__main__":
    a = sys.argv[1:] + [None, None]
    sys.exit(main(a[0] or os.path.join(ROOT, "paper/bt50_paper.tex"),
                  a[1] or os.path.join(ROOT, "results/E018/latex_lint.json")))
