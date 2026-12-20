"""E018-B: number audit of the generated paper/bt50_paper.tex against the verified JSONs in results/E012..E017.

Three independent checks; any failure exits 1.
 1. Every \\dv{key}{payload}: key is in the registry (scripts/e018_paper_values.py) and payload is exactly the
    value read from its JSON and formatted.
 2. Every table and every headline relation is re-derived HERE from the raw JSON files, without the registry thunks:
    each table row is parsed from the .tex and compared field by field, and the arithmetic of the bound is re-checked.
 3. No untagged number: after removing \\dv payloads, comments, labels, citations, file names and layout lengths, any
    remaining number with >= 3 digits, a thousands separator or a decimal point is an error, except the documented
    constants in ALLOWED (years of cited works; 1,023 / 1,024 = 2^10 - 1 / 2^10, the number of legal cuts).
Usage: python3 -I scripts/e018_check_paper_numbers.py [paper/bt50_paper.tex] [results/E018/paper_number_audit.json]"""
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e018_paper_values as V  # noqa: E402

ALLOWED = {"2013", "2015", "2026", "1{,}023", "1{,}024", "1,023", "1,024"}


def R(rel):
    with open(os.path.join(ROOT, "results", rel)) as f:
        return json.load(f)


def num(payload):
    """'6{,}902{,}491{,}710' -> 6902491710 (int) ; other payloads returned as plain strings."""
    s = payload.replace("{,}", "").replace(",", "")
    return int(s) if re.fullmatch(r"\d+", s) else payload.replace(r"\_", "_")


def strip_comments(tex):
    return "\n".join(re.sub(r"(?<!\\)%.*", "", line) for line in tex.split("\n"))


def dv_iter(tex):
    """Yield (key, payload, start, end) for each \\dv{key}{payload} with balanced braces."""
    i = 0
    while True:
        i = tex.find(r"\dv{", i)
        if i < 0:
            return
        j = tex.index("}", i + 4)
        key = tex[i + 4:j]
        assert tex[j + 1] == "{", ("\\dv without payload", key)
        depth, k = 0, j + 1
        while True:
            c = tex[k]
            if c == "{" and tex[k - 1] != "\\":
                depth += 1
            elif c == "}" and tex[k - 1] != "\\":
                depth -= 1
                if depth == 0:
                    break
            k += 1
        yield key, tex[j + 2:k], i, k + 1
        i = k + 1


def table_rows(tex, label):
    i = tex.index(r"\label{" + label + "}")
    a = tex.index(r"\midrule", i) + len(r"\midrule")
    b = tex.index(r"\bottomrule", a)
    rows = []
    for r in tex[a:b].split(r"\\"):
        r = r.replace(r"\midrule", "").strip()
        if r:
            rows.append([c.strip() for c in r.split("&")])
    return rows


def cell(c):
    m = list(dv_iter(c))
    if not m:
        return c.strip()
    assert len(m) == 1, c
    return num(m[0][1])


def main(texpath, outpath):
    tex = strip_comments(open(texpath).read())
    errs = []
    # ---------------------------------------------------------------- 1. registry payloads
    n_dv, keys = 0, set()
    for key, payload, _, _ in dv_iter(tex):
        n_dv += 1
        keys.add(key)
        if key not in V.VALUES:
            errs.append(f"unknown key {key}")
        elif V.render(key) != payload:
            errs.append(f"mismatch {key}: tex={payload!r} json={V.render(key)!r}")
    # ---------------------------------------------------------------- 2. independent re-derivation of the tables
    t_checked = 0
    p1, ob = R("E012/bt_phase1_exact.json"), R("E015/obtm_phase1_exact.json")
    bl = {x["depth"]: x for x in p1["layers"]}
    olay = {x["depth"]: x for x in ob["layers"]}
    rows = table_rows(tex, "tab:phase1")
    for r in rows[:-1]:
        d = int(r[0])
        exp = ([bl[d]["classes"], bl[d]["raw"]] if d in bl else ["--", "--"]) + [olay[d]["classes"]]
        got = [cell(x) for x in r[1:]]
        t_checked += 1
        if got != exp:
            errs.append(f"tab:phase1 d={d}: {got} != {exp}")
    if [cell(x) for x in rows[-1][1:]] != [p1["classes_total"], p1["raw_total"], ob["classes_total"]]:
        errs.append("tab:phase1 totals")
    if sorted(bl) != list(range(p1["diameter"] + 1)) or sorted(olay) != list(range(ob["diameter"] + 1)):
        errs.append("phase-1 layer ranges")
    s16, s17 = R("E016/bt_stage3_exact.json"), R("E017/indep_bt_stage3_exact.json")
    L16 = {x["depth"]: x for x in s16["layers"]}
    L17 = {x["depth"]: x for x in s17["layers"]}
    rows = table_rows(tex, "tab:stage3")
    for r in rows[:-1]:
        d = int(r[0])
        got = [cell(x) for x in r[1:]]
        t_checked += 1
        for L, nm in ((L16, "E016"), (L17, "E017")):
            if got != [L[d]["cells"], L[d]["raw"]] or not L[d]["match"]:
                errs.append(f"tab:stage3 d={d} vs {nm}: {got}")
    tot = [cell(x) for x in rows[-1][1:]]
    if tot != [s17["totals"]["cells"], s17["totals"]["raw"]] or tot != [s16["total_cells"], s16["total_raw"]]:
        errs.append("tab:stage3 totals")
    if sum(x["cells"] for x in s17["layers"]) != tot[0] or sum(x["raw"] for x in s17["layers"]) != tot[1]:
        errs.append("stage-3 layers do not sum to the totals")
    gt, g7 = R("E012/bt_good_tables.json"), R("E014/bt_good7.json")
    for r in table_rows(tex, "tab:good"):
        b = int(r[0])
        exp = [(gt["good_bt_sizes"][str(b)] if b < 7 else g7["good7_sizes"])[str(c)] for c in V.CODES]
        t_checked += 1
        if [cell(x) for x in r[1:]] != exp:
            errs.append(f"tab:good b={b}")
    b7 = R("E014/b7_bt_proof.json")
    fam = {f["family"]: f for f in b7["families"]}
    for r in table_rows(tex, "tab:b7"):
        c = int(r[0])
        f = fam[f"code {c}"]
        exp = [g7["good7_sizes"][str(c)], f["residual"], f["bt7_pc_core_peeling"]["core"],
               f["bt7_pc_core_peeling"]["rounds"], f["bt7_pc_verdict"],
               f["indep_pc2_fast_stop_first"]["bit0"]["status"], f["indep_pc2_fast_stop_first"]["bit1"]["status"]]
        got = [cell(x) for x in r[1:]]
        got = [int(x) if isinstance(x, str) and x.isdigit() else x for x in got]
        t_checked += 1
        if got != exp:
            errs.append(f"tab:b7 c={c}: {got} != {exp}")
        if not (f["bt7_pc_core_peeling"]["core"] < 1024 and f["verdict"] == "B7_EMPTY (both solvers)"):
            errs.append(f"B7 code {c} not closed")
    tcb = {c["id"]: c["tag"] for c in R("E017/proof_tcb_audit.json")["components"]}
    rows = table_rows(tex, "tab:tcb")
    for r in rows:
        t_checked += 1
        if cell(r[2]) != tcb[r[0]]:
            errs.append(f"tab:tcb {r[0]}")
    if sorted(r[0] for r in rows) != sorted(tcb):
        errs.append("tab:tcb component set")
    si, cl = R("E017/stage12_inputs.json"), R("E013/bt10_closure.json")
    sha_exp = {"sha.certs": si["pins"]["artifacts/E013/certs/bt10_certs.bin"]["sha256"],
               "sha.nib": si["pins"]["artifacts/E012/bt_r54_depth.nib"]["sha256"],
               "sha.maxids": si["pins"]["artifacts/E012/bt_max_layer_ids.bin"]["sha256"],
               "sha.p2bt": si["p2bt_cube3d_sha256"]}
    for c in V.CODES:
        sha_exp[f"sha.g6.{c}"] = si["good6_sha256"][f"artifacts/E012/good_bt/d6/good_masks_code{c}.txt"]
        sha_exp[f"sha.g7.{c}"] = si["e014_indep_p2_bt_record"]["good7_files_sha256"][str(c)]
    if sha_exp["sha.certs"] != cl["certificate_sha256"]:
        errs.append("certificate hash differs between E013 and E017")
    je = R("E017/junction_e2e_witnesses.json")
    ks = sorted(list(map(int, k)) for k in je["depth15_keys56_cube3d"])
    sha_exp["sha.keys56"] = hashlib.sha256(json.dumps(ks, separators=(",", ":")).encode()).hexdigest()
    if ks != sorted(list(map(int, k)) for k in s17["depth15_raw_states"]):
        errs.append("56 junction keys != independent BFS depth-15 states")
    kf = os.path.join(ROOT, "artifacts/E017/junction_keys56.json")
    keys_file_checked = os.path.exists(kf)
    if keys_file_checked:
        kk = json.load(open(kf))
        kk = kk.get("keys56", kk) if isinstance(kk, dict) else kk
        if sorted(list(map(int, k)) for k in kk) != ks:
            errs.append("artifacts/E017/junction_keys56.json != recorded keys")
    got_sha = {k: p for k, p, _, _ in dv_iter(tex) if k.startswith("sha.")}
    for k, h in sha_exp.items():
        t_checked += 1
        if got_sha.get(k, "").replace(r"\sha{", "").replace("}{", "").rstrip("}") != h:
            errs.append(f"hash {k}")
    # headline arithmetic, from the raw files
    lj, co = R("E012/bt_lemma_j.json"), R("E016/collapse_audit.json")
    s3d = max(x["depth"] for x in s17["layers"] if x["cells"] > 0)
    rel = {
        "phase-1 diameter 10": p1["diameter"] == 10 and bl[10]["classes"] == cl["records"],
        "stage1+2 = 10 + 6": p1["diameter"] + 6 == 16,
        "stage-3 diameter 15, 5 cells, 56 raw": (s3d, L17[15]["cells"], L17[15]["raw"]) == (15, 5, 56),
        "16 + 14 + 20 = 50": 16 + (s3d - 1) + 20 == 50,
        "junction count 56*3*252": je["scenarios"] == L17[15]["raw"] * 3 * lj["per_axis"]["U"]["nonzero_vectors"],
        "case (i) 56*3*180": je["case_i"] == L17[15]["raw"] * 3 * lj["per_axis"]["U"]["case_i_available"],
        "case (ii) 56*3*72": je["case_ii"] == L17[15]["raw"] * 3 * lj["per_axis"]["U"]["case_ii_only"],
        "junction max 30 = 16 + 14": je["max_W_total"] == 16 + (s3d - 1),
        "B7 six codes": all(f["verdict"] == "B7_EMPTY (both solvers)" for k, f in fam.items() if k.startswith("code")),
        "depth-10 rows all PIG10": cl["tags"]["PIG10"] == cl["records"] and cl["tags"]["OPEN"] == 0,
        "max residual < 1024": R("E017/bt10_nosigtab.json")["max_residual"] < 1024,
        "3x3x3 group order": co["cube_group_order_schreier_sims"] == co["predicate_set_size"] == 43252003274489856000,
        "TCB 6/8/1": R("E017/proof_tcb_audit.json")["tag_counts"] == {"PROVED": 6, "INDEPENDENTLY_REPRODUCED": 8,
                                                                     "CITED_EXTERNAL": 1},
    }
    errs += [f"relation failed: {k}" for k, ok in rel.items() if not ok]
    # ---------------------------------------------------------------- 3. untagged numbers
    body = tex
    spans = [(a, b) for _, _, a, b in dv_iter(tex)]
    for a, b in reversed(spans):
        body = body[:a] + " DV " + body[b:]
    for pat in (r"\\(label|ref|cite|includegraphics|url|bibliography|bibliographystyle|documentclass|usepackage)"
                r"(\[[^\]]*\])?\{[^}]*\}", r"\\begin\{tabular\}\{[^}]*\}", r"\[width=[^\]]*\]", r"p\{[^}]*\}",
                r"\\(begin|end)\{table\}\[[^\]]*\]", r"\\documentclass\[[^\]]*\]", r"\\usepackage\[[^\]]*\]"):
        body = re.sub(pat, " ", body)
    for c in ("1{,}023", "1{,}024", "1,023", "1,024"):
        body = body.replace(c, " CONST ")
    body = re.sub(r"SHA-256|\[\d+\]|\d+\^\\circ", " ", body)
    untagged = []
    for m in re.finditer(r"(?<![A-Za-z\\])\d[\d{},]*(\.\d+)?", body):
        t = m.group(0).rstrip(",{}")
        if t in ALLOWED:
            continue
        digits = re.sub(r"\D", "", t)
        grouped = "{,}" in t or re.fullmatch(r"\d{1,3}(,\d{3})+", t)
        if grouped or (len(digits) >= 3 and "," not in t) or "." in m.group(0):
            line = body.count("\n", 0, m.start()) + 1
            untagged.append(f"line {line}: {t}")
    errs += [f"untagged number {u}" for u in untagged]
    res = {"tex": os.path.relpath(texpath, ROOT), "tex_sha256": hashlib.sha256(open(texpath, "rb").read()).hexdigest(),
           "dv_tags": n_dv, "distinct_keys": len(keys), "registry_keys": len(V.VALUES),
           "table_rows_and_hashes_rederived": t_checked, "relations_checked": len(rel),
           "untagged_numbers": len(untagged), "junction_keys_file_checked": keys_file_checked,
           "mismatches": len(errs), "errors": errs[:50], "status": "PASS" if not errs else "FAIL"}
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    json.dump(res, open(outpath, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("dv_tags", "table_rows_and_hashes_rederived", "untagged_numbers",
                                          "mismatches", "status")}))
    for e in errs[:20]:
        print("ERR", e)
    return 0 if not errs else 1


if __name__ == "__main__":
    a = sys.argv[1:] + [None, None]
    sys.exit(main(a[0] or os.path.join(ROOT, "paper/bt50_paper.tex"),
                  a[1] or os.path.join(ROOT, "results/E018/paper_number_audit.json")))
