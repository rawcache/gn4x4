"""E033: compile the OBTM <= 52 paper and explainer with Tectonic and record the outcome.

    python3 -I scripts/e033_compile_pdfs.py [results/E033/pdf_build.json]

Runs `tectonic -X compile --keep-logs` for paper/obtm52_paper.tex and paper/explainer/obtm52_explainer.tex in a
temporary directory, copies each PDF next to its source (the PDFs are git-ignored, like the BT paper's; they ship in
the release bundle), and records: TeX errors ('!' lines), undefined citations / references, '??' in the log, BibTeX
warnings, overfull / underfull box counts, page count and SHA-256.  PASS iff both compile with no error, no
undefined citation or reference, no BibTeX warning and no overfull box.  Vertical overruns are read from the TeX log
itself, not only from Tectonic's warning stream: every 'Overfull \\hbox' and 'Overfull \\vbox' line of the log is
counted (overfull_hboxes, overfull_vboxes), and so is every 'Float too large for page' warning (floats_too_large), the
form in which a table taller than the text block is reported; any of them fails the build."""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zlib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = ["paper/obtm52_paper.tex", "paper/explainer/obtm52_explainer.tex"]


def pages(pdf):
    d = open(pdf, "rb").read()
    pat = re.compile(rb"/Type\s*/Page(?![s\w])")
    n = len(pat.findall(d))
    for m in re.finditer(rb"stream\r?\n", d):
        try:
            n += len(pat.findall(zlib.decompress(d[m.end():d.find(b"endstream", m.end())])))
        except zlib.error:
            pass
    return n


def build(rel, tmp):
    src = os.path.join(ROOT, rel)
    out = os.path.join(tmp, os.path.basename(rel)[:-4])
    os.makedirs(out)
    p = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", "--outdir", out, os.path.basename(src)],
                       cwd=os.path.dirname(src), capture_output=True, text=True)
    stem = os.path.basename(rel)[:-4]
    log = open(os.path.join(out, stem + ".log"), errors="replace").read() if os.path.exists(os.path.join(out, stem + ".log")) else ""
    blg = os.path.join(out, stem + ".blg")
    blg = open(blg, errors="replace").read() if os.path.exists(blg) else ""
    pdf = os.path.join(out, stem + ".pdf")
    warn = sorted(set(l for l in p.stderr.splitlines() if l.startswith("warning:") and "warnings were issued" not in l))
    rec = {"source": rel, "tectonic_exit": p.returncode,
           "tex_errors": len(re.findall(r"^!", log, re.M)),
           "undefined_citations": len(re.findall(r"Citation .* undefined", log)),
           "undefined_references": len(re.findall(r"Reference .* undefined", log)),
           "question_marks_in_log": log.count("??"),
           "bibtex_warnings": len(re.findall(r"^Warning--", blg, re.M)),
           "overfull_boxes": sum("Overfull" in w for w in warn),
           "overfull_hboxes": len(re.findall(r"^Overfull \\hbox", log, re.M)),
           "overfull_vboxes": len(re.findall(r"^Overfull \\vbox", log, re.M)),
           "floats_too_large": len(re.findall(r"Float too large for page", log)),
           "underfull_boxes": sum("Underfull" in w for w in warn),
           "other_warnings": [w for w in warn if "full \\hbox" not in w and "full \\vbox" not in w][:20]}
    if p.returncode == 0 and os.path.exists(pdf):
        dst = os.path.join(ROOT, rel[:-4] + ".pdf")
        shutil.copyfile(pdf, dst)
        rec.update(pdf=os.path.relpath(dst, ROOT), bytes=os.path.getsize(dst), pages=pages(dst),
                   sha256=hashlib.sha256(open(dst, "rb").read()).hexdigest(),
                   home_path_in_pdf=os.path.dirname(os.path.dirname(ROOT)).encode() in open(dst, "rb").read())
    rec["status"] = "PASS" if (p.returncode == 0 and rec["tex_errors"] == rec["undefined_citations"] ==
                                rec["undefined_references"] == rec["question_marks_in_log"] == rec["bibtex_warnings"] ==
                                rec["overfull_boxes"] == rec["overfull_hboxes"] == rec["overfull_vboxes"] ==
                                rec["floats_too_large"] == 0 and bool(log)
                                and not rec.get("home_path_in_pdf", True)) else "FAIL"
    return rec


def main(out):
    ver = subprocess.run(["tectonic", "--version"], capture_output=True, text=True).stdout.strip()
    with tempfile.TemporaryDirectory() as tmp:
        docs = [build(d, tmp) for d in DOCS]
    res = {"engine": ver, "command": "tectonic -X compile --keep-logs", "documents": docs,
           "status": "PASS" if all(d["status"] == "PASS" for d in docs) else "FAIL"}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({"engine": ver, "status": res["status"], "documents": [
        {k: d.get(k) for k in ("source", "pages", "bytes", "tex_errors", "undefined_citations", "undefined_references",
                               "overfull_boxes", "overfull_hboxes", "overfull_vboxes", "floats_too_large",
                               "underfull_boxes", "status")} for d in docs]}))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "results/E033/pdf_build.json")))
