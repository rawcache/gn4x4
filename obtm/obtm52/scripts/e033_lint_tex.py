"""E033-1: static LaTeX checks for paper/obtm52_paper.tex (and the explainer), mirroring scripts/e018_lint_tex.py.

Runs the E018 checks unchanged (ASCII only, balanced braces / environments / math, labels and refs, citations against
the .bib, figure files, raw special characters, tabular column counts, \\dv arity, an uncompiled page ESTIMATE) and
records which TeX engine, if any, is installed on this machine.
Usage: python3 -I scripts/e033_lint_tex.py [paper/obtm52_paper.tex] [results/E033/latex_lint.json]"""
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e018_lint_tex as L  # noqa: E402

ENGINES = ("latexmk", "pdflatex", "tectonic", "xelatex", "lualatex")


def main(path, out):
    rc = L.main(path, out)
    res = json.load(open(out))
    found = {e: shutil.which(e) is not None for e in ENGINES}
    res["tex_engine"] = ("installed: " + ", ".join(e for e, ok in found.items() if ok)) if any(found.values()) else \
        "none installed (" + "/".join(ENGINES) + " not found); PDF not compiled, page count is an estimate"
    res["tex_engines_found"] = found
    json.dump(res, open(out, "w"), indent=1)
    return rc


if __name__ == "__main__":
    a = sys.argv[1:] + [None, None]
    sys.exit(main(a[0] or os.path.join(ROOT, "paper/obtm52_paper.tex"),
                  a[1] or os.path.join(ROOT, "results/E033/latex_lint.json")))
