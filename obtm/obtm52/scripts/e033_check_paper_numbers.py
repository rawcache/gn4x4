"""E033-1 / E034: number audit of the generated paper/obtm52_paper.tex against the verified JSONs in results/E012..E034
(mirrors scripts/e018_check_paper_numbers.py).

Four independent checks; any failure exits 1.
 1. Every \\dv{key}{payload}: key is in the registry (scripts/e033_paper_values.py) and payload is exactly the value
    read from its JSON and formatted.
 2. Every table and every headline relation is re-derived HERE from the raw JSON files, without the registry thunks:
    each table row is parsed from the .tex and compared field by field across all JSONs that record it (E015 vs the
    E031 census vs the E032 checker for the phase-1 layers; E032 vs E019 vs the published counts for stage 3; the
    census vs the certificate summary for depth 11), and the arithmetic of the bound is re-checked.
 3. Claim discipline (E034): the main theorem is unconditional and its label is exactly the one of the E034 global
    certificate (GLOBAL_CERTIFIED, PO-9 the only cited component, no reported or argued condition); the conditional
    label appears only as the earlier version's; the proofs of Theorem T1, Lemma D, Lemma B1a and Lemma SS are present;
    the result is called author-reported with independent review invited; the refuted OBTM junction lemma (PO-17) is
    never cited; the TCB table marks the sampled re-checks as SAMPLED; no owner TODO is left.
 4. No untagged number: after removing \\dv payloads, comments, labels, citations, file names and layout lengths, any
    remaining number with >= 3 digits, a thousands separator or a decimal point is an error, except the documented
    constants in ALLOWED (years of cited works; 1,023 / 1,024 = 2^10 - 1 / 2^10, the number of legal cuts).
Usage: python3 -I scripts/e033_check_paper_numbers.py [paper/obtm52_paper.tex] [results/E036/paper_number_audit.json]
E035: the TCB and certificate are read from results/E035 (O15 INDEPENDENTLY_REPRODUCED, counts 6/4/6/1); claim checks
add the self-contained Appendix C, the T_k wording and the author's-classification wording.
E036: the TCB and certificate are read from results/E036 (O4, O6 INDEPENDENTLY_REPRODUCED, counts 6/6/4/1, 0 SAMPLED);
the switch table is re-derived from results/E032 (SS5) and results/E036/indep_switch_complete.json (SS6 layer 6,
SwitchSafe_7 layer 7), every row COMPLETE; no TCB row may say SAMPLED."""
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e033_paper_values as V  # noqa: E402
from e018_check_paper_numbers import strip_comments, dv_iter, num  # noqa: E402  (pure text helpers)

ALLOWED = {"2013", "2015", "2026", "1{,}023", "1{,}024", "1,023", "1,024"}


def R(rel):
    with open(os.path.join(ROOT, "results", rel)) as f:
        return json.load(f)


def table_rows(tex, label):
    i = tex.index(r"\label{" + label + "}")
    a = tex.index(r"\midrule", i) + len(r"\midrule")
    b = tex.index(r"\bottomrule", a)
    rows = []
    for r in tex[a:b].split(r"\\"):
        r = re.sub(r"\\addlinespace(\[[^]]*\])?", "", r.replace(r"\midrule", "")).strip()   # row spacing only
        if r:
            rows.append([c.strip() for c in r.split("&")])
    return rows


def cells(c):
    """All \\dv payloads of a table cell, as ints where numeric."""
    return [num(p) for _, p, _, _ in dv_iter(c)]


def one(c):
    v = cells(c)
    assert len(v) == 1, c
    return v[0]


def unsha(p):
    return p.replace(r"\sha{", "").replace("}{", "").rstrip("}")


def env(tex, name, label):
    i = tex.index(r"\label{" + label + "}")
    a = tex.rfind(r"\begin{" + name + "}", 0, i)
    b = tex.index(r"\end{" + name + "}", i)
    return tex[a:b]


def main(texpath, outpath):
    tex = strip_comments(open(texpath).read())
    raw_tex = open(texpath).read()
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
    # ---------------------------------------------------------------- 2. independent re-derivation
    t_checked = 0
    ob = R("E015/obtm_phase1_exact.json")
    cen = R("E031/d11_census.json")
    pc = R("E032/po13c_nosigtab.json")
    hist = [x["classes"] for x in sorted(ob["layers"], key=lambda x: x["depth"])]
    if not (hist == cen["nib_histogram"] == pc["depth_counts"]):
        errs.append("phase-1 histogram differs between E015, E031 census and E032 checker")
    rows = table_rows(tex, "tab:phase1")
    for r in rows[:-1]:
        d = int(r[0])
        lay = [x for x in ob["layers"] if x["depth"] == d][0]
        t_checked += 1
        if [one(r[1]), one(r[2])] != [lay["classes"], lay["raw"]] or lay["classes"] != pc["depth_counts"][d]:
            errs.append(f"tab:phase1 d={d}")
    if [one(x) for x in rows[-1][1:]] != [ob["classes_total"], ob["raw_total"]] or sum(hist) != ob["classes_total"]:
        errs.append("tab:phase1 totals")
    # stage 3: E032 independent, E019 first search, published counts
    s32, s19, pub = R("E032/indep_obtm_stage3_exact.json"), R("E019/obtm_stage3_exact.json"), R("E019/published_counts.json")
    L32 = {x["depth"]: x for x in s32["layers"]}
    L19 = {x["depth"]: x for x in s19["layers"]}
    rows = table_rows(tex, "tab:stage3")
    for r in rows[:-1]:
        d = int(r[0])
        got = [one(r[1]), one(r[2])]
        t_checked += 1
        for nm, exp in (("E032", [L32[d]["cells"], L32[d]["raw"]]), ("E019", [L19[d]["cells"], L19[d]["raw"]]),
                        ("published", [pub["chen_cells"][d], pub["rokicki_raw"][d]])):
            if got != exp:
                errs.append(f"tab:stage3 d={d} vs {nm}: {got} != {exp}")
    tot = [one(x) for x in rows[-1][1:]]
    if not (tot == [s32["totals"]["cells"], s32["totals"]["raw"]] == [s19["total_cells"], s19["total_raw"]]
            == [pub["total_cells"], pub["total_raw"]]):
        errs.append("tab:stage3 totals")
    if sorted(L32) != list(range(17)) or s32["depth16"]["cells"] != L32[16]["cells"] or \
            s32["depth16"]["raw"] != L32[16]["raw"] or s19["b16_cells_written"] != L32[16]["cells"]:
        errs.append("stage-3 depth range or B16 size")
    # depth 11 census
    d11 = R("E031/d11_full_certified.json")
    st = cen["status_counts"]
    rows = table_rows(tex, "tab:d11")
    want = {"C46\\_ONLY": "CLOSED_C46_ONLY", "11\\_MIXED": "CLOSED_11_MIXED", "12\\_SS5": "CLOSED_12_SS5",
            "C18\\_ONLY": "CLOSED_C18_ONLY", "18\\_MIXED": "CLOSED_18_MIXED", "18\\_SS5": "CLOSED_18_SS5"}
    seen = 0
    for r in rows:
        m = re.match(r"\\texttt\{([^}]*)\}", r[0])
        tag = m.group(1) if m else r[0]
        t_checked += 1
        v = one(r[-1])
        if tag in want:
            seen += 1
            if v != st[want[tag]] or v != d11["census"]["status_counts"][want[tag]]:
                errs.append(f"tab:d11 {tag}")
        elif tag == "PEEL":
            if v != cen["residual_verdicts"]["PEEL"]:
                errs.append("tab:d11 PEEL")
        elif tag == "PIG":
            if v != cen["residual_verdicts"]["PIG"]:
                errs.append("tab:d11 PIG")
        elif tag.startswith("dual total"):
            if v != cen["totals"]["dual_verified"] or v != sum(st[w] for w in want.values()):
                errs.append("tab:d11 dual total")
        elif tag.startswith("residual total"):
            if v != cen["totals"]["residual_certified"] or v != st["FALLBACK_RESIDUAL"]:
                errs.append("tab:d11 residual total")
        elif tag == "layer":
            if v != cen["depth11_classes"] or v != hist[11] or v != sum(st.values()):
                errs.append("tab:d11 layer")
    if seen != 6:
        errs.append("tab:d11 statuses")
    # composition
    gc = R("E036/obtm52_global_certificate.json")
    gc34 = R("E034/obtm52_global_certificate.json")
    gc32 = R("E032/obtm52_global_certificate.json")
    d12 = R("E029/d12_full_certified.json")
    rows = table_rows(tex, "tab:composition")
    exp = [sum(hist[:11]), hist[11], hist[12], sum(hist)]
    got = [cells(r[1])[0] for r in rows]
    t_checked += len(rows)
    if got != exp or [s["classes"] for s in gc["strata"]] != exp[:3] or d12["census"]["depth12_classes"] != hist[12] \
            or [(x["stratum"], x["classes"], x["stage12_max"]) for x in gc["strata"]] != \
            [(x["stratum"], x["classes"], x["stage12_max"]) for x in gc32["strata"]]:
        errs.append(f"tab:composition {got} != {exp}")
    # TCB
    tcb = {c["id"]: c["tag"] for c in R("E036/obtm52_proof_tcb_audit.json")["components"]}
    rows = table_rows(tex, "tab:tcb")
    for r in rows:
        t_checked += 1
        if num(list(dv_iter(r[2]))[0][1]) != tcb[r[0]]:
            errs.append(f"tab:tcb {r[0]}")
    if sorted(r[0] for r in rows) != sorted(tcb):
        errs.append("tab:tcb component set")
    o6 = [r for r in rows if r[0] == "O6"][0][3]
    if not o6.startswith("full") or any("SAMPLED" in r[3] for r in rows):
        errs.append("tab:tcb: O6 must be full and no row may be SAMPLED (E036)")
    # switch table: verdict splits sum to the masks, zero mismatches, every row COMPLETE (E032 SS5 + E036 SS6 / SW7)
    sw = R("E032/indep_switch_stream_audit.json")["runs"]
    s36 = R("E036/indep_switch_complete.json")
    t36 = s36["totals"]
    runs = [("SS5_complete", sw["SS5_complete"]["masks"], sw["SS5_complete"]["verdicts"],
             sw["SS5_complete"]["reference"]["verdict_mismatches"]),
            ("E036_SS6_layer6", s36["layers"]["sw6"]["masks"], s36["layers"]["sw6"]["verdicts"], t36["verdict_mismatches"]),
            ("E036_SW7_layer7", s36["layers"]["sw7"]["masks"], s36["layers"]["sw7"]["verdicts"], t36["verdict_mismatches"])]
    rows = table_rows(tex, "tab:switch")
    if len(rows) != len(runs):
        errs.append("tab:switch row count")
    for r, (run, masks, v, mism) in zip(rows, runs):
        t_checked += 1
        if one(r[1]) != masks or cells(r[2]) != [v["SAFE"], v["SWITCH_SAFE"], v["UNSAFE_UNDISCHARGED"]] or \
                sum(v.values()) != masks or mism != 0 or not r[3].startswith("COMPLETE"):
            errs.append(f"tab:switch {run}")
    # hashes
    b46, b18 = R("E028/b46_exact.json"), R("E030/b18_exact.json")
    e19man = {l.split()[1]: l.split()[0] for l in open(os.path.join(ROOT, "results/E019/MANIFEST.sha256")) if l.strip()}
    e15man = {l.split()[1]: l.split()[0] for l in open(os.path.join(ROOT, "results/E015/MANIFEST.sha256")) if l.strip()}
    sha_exp = {"sha.nib": e15man["artifacts/E015/obtm_r54_depth.nib"],
               "sha.targets": R("E028/clean_obtm_targets.json")["sha256"],
               "b46.sha0": b46["parities"]["p0"]["sha256"], "b46.sha1": b46["parities"]["p1"]["sha256"],
               "b18.sha0": b18["equality_p0"]["sha256_enum_bset"],
               "b18.sha1": b18["equality_p0"]["file_sha256_p1"],
               "sha.ss6_46": b46["family_sha256"], "sha.ss6_18": b18["family_sha256"],
               "d11.ledger_sha": d11["ledger"]["sha256"], "s3.b16_sha": s32["dev_b16_dump"]["sha256"],
               "s3.e19_b16_sha": e19man["artifacts/E019/obtm_b16_cells.bin"]}
    if pc["inputs"]["nib_sha256"] != sha_exp["sha.nib"] or pc["inputs"]["target_table_sha256"] != sha_exp["sha.targets"]:
        errs.append("nib / target hash differs between E015/E028 and the E032 checker")
    got_sha = {k: unsha(p) for k, p, _, _ in dv_iter(tex) if "sha" in k}
    for k, h in sha_exp.items():
        t_checked += 1
        if got_sha.get(k) != h:
            errs.append(f"hash {k}")
    lp = os.path.join(ROOT, "artifacts/E031/d11/ledger.jsonl")
    ledger_file_checked = os.path.exists(lp)
    if ledger_file_checked and hashlib.sha256(open(lp, "rb").read()).hexdigest() != sha_exp["d11.ledger_sha"]:
        errs.append("artifacts/E031/d11/ledger.jsonl differs from its recorded hash")
    # headline arithmetic, from the raw files
    s12 = max(s["stage12_max"] for s in gc["strata"])
    s3d = max(x["depth"] for x in s32["layers"] if x["cells"] > 0)
    tc = R("E036/obtm52_proof_tcb_audit.json")
    tc35 = R("E035/obtm52_proof_tcb_audit.json")
    s2, bi = R("E036/indep_stage2_obtm36.json"), R("E036/indep_bridge_facts.json")
    it, bf = R("E035/indep_transport_check.json"), R("E035/bridge_facts.json")
    tt, ti = R("E034/obtm_transport_check.json"), R("E034/e3_r_d4h_invariance.json")
    ss = sw["SS5_complete"]["verdicts"]
    rel = {
        "phase-1 diameter 12": ob["diameter"] == 12 and len(hist) == 13,
        "strata partition the classes": sum(s["classes"] for s in gc["strata"]) == ob["classes_total"]
                                        and gc["strata_cover_all_classes"],
        "stage-1+2 max 17": s12 == 17 and d11["census"]["depth11_classes"] == hist[11],
        "stage-3 diameter 16 (both searches)": s3d == 16 == s19["diameter"] == s32["diameter"],
        "17 + 15 = 16 + 16 = 32": s12 + (s3d - 1) == (s12 - 1) + s3d == 32,
        "32 + 20 = 52 = certificate": max(s12 + s3d - 1, s12 - 1 + s3d) + 20 == 52 == gc["bound"]["total"],
        "label GLOBAL_CERTIFIED (E036, = E034)": gc["label"] == gc34["label"] == "GLOBAL_CERTIFIED" and gc["status"] == "PASS"
                                                and gc["bound"] == gc34["bound"] and gc["strata"] == gc34["strata"],
        "PO-9 the only external citation": sorted(gc["external_citation"]) == ["PO-9"],
        "PO-13d, PO-15b, SwitchShift discharged": sorted(gc["discharged_conditions"]) == ["PO-13d", "PO-15b",
                                                                                         "SwitchShift", "self-containment"]
                                                  and all(v.startswith("PROVED") for v in
                                                          gc["discharged_conditions"].values()),
        "E032 record kept conditional": gc32["label"] == "GLOBAL_LITERATURE_CONDITIONAL",
        "E034 checks all pass, sigtab not opened": tt["status"] == ti["status"] == "PASS"
                                                   and all(tt["checks_pass"].values())
                                                   and tt["sigtab_opened"] is False and ti["sigtab_opened"] is False,
        "E3 / R invariant under all of D4h": ti["summary"]["E3_invariant"] == ti["summary"]["R_invariant"] == "16/16"
                                             and ti["summary"]["C3_membership_violations"] == 0
                                             and ti["summary"]["centre_key_checks"] == 16 * 2 * 70 ** 3,
        "LOW-HIGH edge structure (F10)": ti["one_LOW_one_HIGH_per_edge"] and ti["partner_swaps_LOW_HIGH"],
        "D4h LOW->LOW + LOW->HIGH = 16": ti["summary"]["LOW_to_LOW"] + ti["summary"]["LOW_to_HIGH"] == 16,
        "squares 1728 = 48 x 36": tt["a_alphabet_and_squares"]["r54_squares_kprime_eq_k_unique"] == f"{48 * 36}/{48 * 36}",
        "frames / targets 864 = 48 x 18": tt["b_targets_frames_parity"]["target_images_are_targets"] == f"{48 * 18}/{48 * 18}",
        "d11 dual + residual = layer": cen["totals"]["dual_verified"] + cen["totals"]["residual_certified"] == hist[11],
        "d11 PEEL + PIG = residual": sum(cen["residual_verdicts"].values()) == cen["totals"]["residual_certified"],
        "d11 zero missing/extra/dup/open/rejected": all(cen[k] == 0 for k in ("missing", "extra", "duplicates", "open",
                                                                              "rejected")),
        "d12 PIG + PEEL = layer": sum(sum(r["producer_counts"].values()) for r in d12["runs"]) == hist[12]
                                   == d12["rows_certified"],
        "B(46) 592 + 487 = 1079": b46["parities"]["p0"]["pairings"] + b46["parities"]["p1"]["pairings"] == 1079,
        "B(18,0) two enumerators": b18["equality_p0"]["exact_set_equality"] and b18["equality_p0"]["sha256_identical"],
        "SS5 complete 31,278 masks": sum(ss.values()) == sw["SS5_complete"]["masks"] == 31278,
        "B16 set equality": s32["b16_xmap"]["b16_set_equal"] and s32["b16_xmap"]["only_in_indep"] == 0
                            and s32["b16_xmap"]["only_in_e019_mapped"] == 0,
        "TCB tag counts (E036)": tc["tag_counts"] == {"CITED_EXTERNAL": 1, "INDEPENDENTLY_REPRODUCED": 6,
                                                      "LOCAL_CERTIFIED": 4, "PROVED": 6} and tc["status"] == "PASS"
                          and tc["literature_conditions"] == [] and tc["cited_external"] == ["R"]
                          and tc["sampled_second_implementation_checks"] == 0
                          and tc["single_implementation_components"] == [],
        "TCB tag counts (E035 record)": tc35["tag_counts"] == {"CITED_EXTERNAL": 1, "INDEPENDENTLY_REPRODUCED": 4,
                                                               "LOCAL_CERTIFIED": 6, "PROVED": 6},
        "E036 O4: 48/48 stage-2 layers equal": s2["status"] == "PASS" and s2["totals"]["layers_equal"] == 48
                                              == s2["totals"]["files_bit_for_bit"] and s2["totals"]["missing_masks"]
                                              == s2["totals"]["extra_masks"] == 0,
        "E036 F23-F26 second program agrees": bi["status"] == "PASS" and bi["comparison"]["mismatches"] == 0,
        "E036 switch complete": s36["status"] == "PASS" and t36["errors"] == t36["verdict_mismatches"]
                                == t36["survivor_count_mismatches"] == t36["undischarged_in_scope"] == 0
                                and t36["masks"] == t36["masks_in_scope"] == s36["layers"]["sw6"]["masks"]
                                + s36["layers"]["sw7"]["masks"]
                                and t36["switch_witnesses_checked"] == t36["switch_witnesses_reproduced"]
                                and all(f.get("set_equal", f.get("equal")) for f in s36["family_rebuild"].values()),
        "former conditions proved": (tcb["O7"], tcb["O13"], tcb["O14"], tcb["O15"], tcb["R"]) ==
                                    ("PROVED", "PROVED", "PROVED", "INDEPENDENTLY_REPRODUCED", "CITED_EXTERNAL")
                                    and (tcb["O4"], tcb["O6"]) == ("INDEPENDENTLY_REPRODUCED",) * 2,
        "E035 clean-room checker agrees with E034": it["status"] == "PASS" and it["sigtab_opened"] is False
                                                   and it["agreement_with_E034"]["n_mismatches"] == 0
                                                   and it["facts"]["F9"]["centre_key_checks"] == ti["summary"]["centre_key_checks"],
        "E035 bridge facts pass": bf["status"] == "PASS" and all(bf["checks_pass"].values()) and bf["sigtab_opened"] is False,
    }
    errs += [f"relation failed: {k}" for k, ok in rel.items() if not ok]
    # ---------------------------------------------------------------- 3. claim discipline
    thm = env(tex, "theorem", "thm:main")
    flat = re.sub(r"\s+", " ", tex)
    claims = {
        "main theorem unconditional": "Condition" not in thm and "If " not in thm and r"\Dfour \le" in thm
                                      and r"\newtheorem{condition}" not in tex and "cond:" not in tex,
        "label printed": r"\dv{label}{GLOBAL\_CERTIFIED}" in tex,
        "conditional label only as the earlier version": all(
            "earlier version" in flat[max(0, m.start() - 80):m.start()]
            for m in re.finditer(r"GLOBAL\\_LITERATURE\\_CONDITIONAL", flat)),
        "proofs present": all(r"\label{" + x + "}" in tex for x in (
            "thm:transport", "lem:d", "cor:t11", "cor:t12", "lem:b1a", "lem:ss", "thm:good17", "tab:facts_t1",
            "tab:facts_cov", "rem:canon", "app:switchshift", "app:t1r", "app:bridges", "tab:facts_c", "lem:L",
            "lem:track", "lem:actualcut", "lem:lowcut", "lem:sign", "prop:entry", "lem:e3closed", "prop:b2", "lem:rl",
            "cor:physical", "rem:tk", "tab:attribution", "fig:deps")) and tex.count(r"\begin{proof}") >= 20,
        "T_k never called an automorphism": all(re.search(r"\bnot\b", m.group(0)) for m in
                                                re.finditer(r"T_k[^.]{0,80}?\bautomorphism", flat))
                                            and "cost-preserving bijection of the labelled cube group" in flat
                                            and r"T_k(\mathrm{id})" in flat,
        "Appendix C before the hashes appendix": 0 < tex.find(r"\label{app:bridges}") < tex.find(r"\label{app:hashes}"),
        "GLOBAL_CERTIFIED is the author's classification": "author's classification" in flat
                                                           and "peer review remain open" in flat,
        "author-reported, review invited": "author-reported" in flat and "independent review is invited" in flat
                                           and "not been independently reviewed" in flat,
        "only PO-9 cited externally": "cites only~\\cite{rokicki2013}" in tex,
        "refuted junction lemma not cited": "PO-17" not in tex and "S8" not in tex,
        "PO-13d / PO-15b / PO-9 all named": all(x in tex for x in ("PO-13d", "PO-15b", "PO-9")),
        "author and affiliation": "Satchit Seth" in tex and "Independent Researcher" in tex,
        "release DOIs, repository and licences": all(x in tex for x in (
            r"\url{https://doi.org/10.5281/zenodo.25441265}", r"\url{https://doi.org/10.5281/zenodo.25441264}", r"\url{https://doi.org/10.5281/zenodo.25182569}",
            r"\url{https://github.com/rawcache/gn4x4}", "MIT License", "CC~BY~4.0")),
        "no owner TODO left": "TODO" + "(owner)" not in raw_tex,
    }
    errs += [f"claim check failed: {k}" for k, ok in claims.items() if not ok]
    # ---------------------------------------------------------------- 4. untagged numbers
    body = tex
    spans = [(a, b) for _, _, a, b in dv_iter(tex)]
    for a, b in reversed(spans):
        body = body[:a] + " DV " + body[b:]
    for pat in (r"\\(label|ref|cite|includegraphics|url|bibliography|bibliographystyle|documentclass|usepackage)"
                r"(\[[^\]]*\])?\{[^}]*\}", r"\\begin\{tabular\}\{[^}]*\}", r"\[width=[^\]]*\]", r"p\{[^}]*\}",
                r"\\(begin|end)\{table\}\[[^\]]*\]", r"\\documentclass\[[^\]]*\]", r"\\usepackage\[[^\]]*\]"):
        body = re.sub(pat, " ", body)
    for c in ("1{,}023", "1{,}024", "1,023", "1,024", "CC~BY~4.0"):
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
           "table_rows_and_hashes_rederived": t_checked, "relations_checked": len(rel), "claim_checks": len(claims),
           "untagged_numbers": len(untagged), "ledger_file_checked": ledger_file_checked,
           "mismatches": len(errs), "errors": errs[:50], "status": "PASS" if not errs else "FAIL"}
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    json.dump(res, open(outpath, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("dv_tags", "distinct_keys", "table_rows_and_hashes_rederived",
                                          "relations_checked", "claim_checks", "untagged_numbers", "mismatches",
                                          "status")}))
    for e in errs[:30]:
        print("ERR", e)
    return 0 if not errs else 1


if __name__ == "__main__":
    a = sys.argv[1:] + [None, None]
    sys.exit(main(a[0] or os.path.join(ROOT, "paper/obtm52_paper.tex"),
                  a[1] or os.path.join(ROOT, "results/E036/paper_number_audit.json")))
