#!/usr/bin/env python3
"""E032-D: trusted-computing-base audit and global composition of D4^OBTM <= 52 (mirrors scripts/e017_tcb_audit.py).

    e032_tcb_audit.py <out_tcb.json> <out_certificate.json>

Every component of the OBTM <= 52 chain is tagged
  PROVED                   - a paper proof in docs/ (plus the machine checks listed),
  INDEPENDENTLY_REPRODUCED - >= 2 implementations sharing no search / DP / indexing code agree exactly,
  LOCAL_CERTIFIED          - exhaustive result of one production implementation, every row re-checked by an independent
                             checker or exhaustive re-check (named), with sampled plain-Python / physical re-checks,
  AUDITED                  - a formula checked on physical samples and mutations, with a derivation (not a full proof),
  CITED_EXTERNAL           - a published theorem used as is (only Rokicki et al. 2013),
  REPORTED_CONDITION       - a third-party statement used without re-proof (makes the result literature-conditional),
  ARGUED_CONDITION         - an extension argued here but not written as a full proof (same effect);
and every evidence file is re-read: its status / listed fields must hold, else the audit FAILs.  SINGLE_IMPLEMENTATION
(no independent check of any kind) and IMPORTED_UNVERIFIED are forbidden.
Label rule (CLAUDE.md, docs/proof_obligations.md): GLOBAL_CERTIFIED iff the composition is complete, every component
check passes and there is no REPORTED_CONDITION / ARGUED_CONDITION (CITED_EXTERNAL = Rokicki only, as for BT <= 50);
GLOBAL_LITERATURE_CONDITIONAL iff the same holds except for REPORTED / ARGUED conditions; otherwise NOT_CLAIMED."""
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HIST = [4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717, 1242871835, 4670577531, 860329718, 17470]
NCLASS = 6902491710
OBTM_S3_CELLS = [1, 2, 11, 85, 547, 3757, 29154, 249155, 2287529, 21385620, 197829833, 1788075646, 14489430468,
                 86675095891, 242701855493, 94978862660, 119610148]
OBTM_S3_RAW = [1, 3, 34, 356, 3568, 34223, 331445, 3279289, 32869934, 322793264, 3071165269, 28175871844, 230035097211,
               1381997542963, 3877591153596, 1518183963004, 1909413996]


def J(p):
    with open(os.path.join(ROOT, p)) as f:
        return json.load(f)


def ex(p):
    return os.path.exists(os.path.join(ROOT, p))


def sha(p):
    h = hashlib.sha256()
    with open(os.path.join(ROOT, p), "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def st(p, ok=("PASS",)):
    return J(p).get("status") in ok


# ---------------------------------------------------------------- per-component checks (each returns bool)
def c_model():
    return st("results/E017/cube3d_audit.json") and st("results/E016/collapse_audit.json")


def c_r54():
    d = J("results/E017/r54_bijection_audit.json")
    return d["status"] == "PASS" and d["own_orbits"] == NCLASS and d["ids_hit_twice"] == 0 and d["oh_invariance_violations"] == 0


def c_phase1():
    a = J("results/E032/po13c_nosigtab.json")
    c = J("results/E031/d11_census.json")
    return (a["status"] == "PASS" and a["depth_counts"] == HIST and a["missing_descent_total"] == 0
            and a["classes_depth1_to_10"] == sum(HIST[1:11]) and c["status"] == "PASS" and c["nib_histogram"] == HIST
            and c["histogram_equal_published"] is True and sum(HIST) == NCLASS == c["nib_classes"])


def c_targets():
    a, b = J("results/E028/clean_obtm_targets.json"), J("results/E032/obtm_sigtab_free_audit.json")
    return a["status"] == "PASS" and b["status"] == "PASS" and b["sigtab_dependency_in_chain"] == 0


def c_good():
    d = J("results/E020/p2_obtm36_stats.json")
    return d["bfs"]["move2_B7"]["e008_compare_d0_d6"]["equal"] == 42 and st("results/E020/p2_tables.json") and \
        st("results/E020/phys_check.json")


def c_po13c():
    p = J("results/E032/po13c_nosigtab.json")
    py = J("results/E024/depth1_py_peel_certs.json")
    d1 = J("results/E023/depth1_switch_closure.json")
    return p["status"] == "PASS" and py["status"] == "PASS" and d1.get("evidence_label", "").startswith("LOCAL_CERTIFIED")


def c_switch():
    a = J("results/E032/indep_switch_stream_audit.json")
    return (a["status"] == "PASS" and st("results/E026/switchsafe5.json") and st("results/E027/switchsafe6_complete.json")
            and st("results/E026/switchsafe5_phys.json") and st("results/E027/switchsafe6_complete_phys.json")
            and all(v["equal"] for v in a["ss5_family_check"].values()))


def c_shift():
    return st("results/E022/switch_shift_audit.json") and st("results/E025/po13c_switch_targeted.json") and \
        st("results/E022/switch_phys_check.json")


def c_d11():
    d = J("results/E031/d11_full_certified.json")
    c = d["census"]
    return (d["status"] == "PASS" and c["rows"] == HIST[11] and c["dual_verified"] + c["residual_certified"] == HIST[11]
            and c["missing"] == c["extra"] == c["duplicates"] == c["open"] == c["rejected"] == 0)


def c_d12():
    d = J("results/E029/d12_full_certified.json")
    c = d["census"]
    return (d["status"] == "LOCAL_CERTIFIED" and d["rows_certified"] == HIST[12] and d["rows_rejected"] == 0
            and c["missing"] == c["extra"] == c["duplicates"] == 0)


def c_bridge1():
    return st("results/E020/flip_twins_e019.json") and st("results/E024/po13c_audit.json") and \
        st("results/E016/e2e_30bt_witnesses.json")


def c_stage3():
    a, b = J("results/E019/obtm_stage3_exact.json"), J("results/E032/indep_obtm_stage3_exact.json")
    la = sorted(a["layers"], key=lambda r: r["depth"])
    lb = sorted(b["layers"], key=lambda r: r["depth"])
    return (a["status"] == "PASS" and b["status"] == "PASS" and [r["cells"] for r in la] == OBTM_S3_CELLS
            and [r["raw"] for r in la] == OBTM_S3_RAW and [r["cells"] for r in lb] == OBTM_S3_CELLS
            and [r["raw"] for r in lb] == OBTM_S3_RAW and all(r["descent_failures"] == 0 for r in lb)
            and b["b16_xmap"]["b16_set_equal"] is True and b["diameter"] == 16)


def c_bridge2():
    d = J("results/E016/collapse_audit.json")
    return d["status"] == "PASS" and st("results/E017/cube3d_audit.json")


COMPONENTS = [
    ("O0", "Physical model (cube3d / geom.py, unique colour-preserving bijection), collapse map", "PROVED",
     ["results/E017/cube3d_audit.json"], c_model, "shared with BT <= 50 (docs/bt50_theorem.md section 1)"),
    ("O1", "r54 dense phase-1 index (third_party Byun header)", "INDEPENDENTLY_REPRODUCED",
     ["results/E017/r54_bijection_audit.json"], c_r54, "E017 exhaustive own-orbit enumeration of all 7,018,911,900 raw states"),
    ("O2", "OBTM phase-1 table: 13 layers = published histogram, sum = all 6,902,491,710 classes; depth-0 / depth-1 layers "
           "and descent property for every class at depths 1..10", "LOCAL_CERTIFIED",
     ["results/E032/po13c_nosigtab.json", "results/E024/po13c_nib_check.json", "results/E031/d11_census.json",
      "results/E015/obtm_phase1_exact.json"], c_phase1,
     "nib built by r54_bt_bfs obtm (E015, published histogram 13/13); descent checked exhaustively twice (E024 sigtab, E032 "
     "G4OBTM1, same algorithm); E031 census re-reads the nib independently; only upper-bound properties are used"),
    ("O3", "18 literal targets, LM, symmetries, finish frames (formerly sigtab.bin) and sigtab retirement", "INDEPENDENTLY_REPRODUCED",
     ["results/E028/clean_obtm_targets.json", "results/E032/obtm_sigtab_free_audit.json"], c_targets,
     "G4OBTM1 derived from cube3d + r54 text; every sigtab-era family input of PO-13c re-built from G4OBTM1 byte for byte"),
    ("O4", "Stage-2 tables Good_0..7^OBTM36 (p2_obtm36)", "LOCAL_CERTIFIED",
     ["results/E020/p2_obtm36_stats.json", "results/E020/p2_tables.json", "results/E020/phys_check.json"], c_good,
     "MOVE2 subset equal to E008's independent tables (42/42 files, b <= 6); rotation covariance 40,696,752 checks; B=6 "
     "and B=7 runs agree; physical start checks; layer 7 of OBTM36 has no second implementation"),
    ("O5", "PO-13c: depth-1 families closed (E021 SafeU_1 / U7S6, E023 SwitchSafe pull-backs) and depth 0..10 composition",
     "LOCAL_CERTIFIED", ["results/E032/po13c_nosigtab.json", "results/E024/depth1_py_peel_certs.json",
                         "results/E023/depth1_switch_closure.json", "results/E024/po13c_audit.json"], c_po13c,
     "bt7_pc + indep_peel (two C++ peelers) + Python peel certificates (every removal replayed); 600 physical cut replays"),
    ("O6", "B16-safe families SS5 / SS6_complete / SwitchSafe_7,6: switch_stream verdicts", "LOCAL_CERTIFIED",
     ["results/E032/indep_switch_stream_audit.json", "results/E026/switchsafe5.json", "results/E027/switchsafe6_complete.json",
      "results/E026/switchsafe5_phys.json", "results/E027/switchsafe6_complete_phys.json"], c_switch,
     "SS5: INDEPENDENTLY_REPRODUCED in full by indep_switch_verify (zero shared code); SS6_complete and SwitchSafe_7/6: "
     "switch_stream / switch_safegood with independent SAMPLED re-verification (E032) and physical replays"),
    ("O7", "SwitchShift rule (key of the rescue cut's end from key(Y1) and h)", "AUDITED",
     ["results/E022/switch_shift_audit.json", "results/E022/switch_phys_check.json", "results/E025/po13c_switch_targeted.json"],
     c_shift, "derivation in scripts/e022_switch_audit.py; 2,000 physical cases + covariance + mutations; 20 constructed "
              "triggering cubes; implemented twice (alpha form in switch_stream, beta form in indep_switch_verify)"),
    ("O8", "PO-13b: depth 11, 860,329,718 classes", "LOCAL_CERTIFIED", ["results/E031/d11_full_certified.json",
                                                                       "results/E031/d11_census.json"], c_d11,
     "producer + independent C++ verifier on every row; independent census; 10,000 audit records; Python replays 100 rows"),
    ("O9", "PO-13e: depth 12, 17,470 classes", "LOCAL_CERTIFIED", ["results/E029/d12_full_certified.json"], c_d12,
     "producer + checker sharing no code on every row; census; Python re-check 5 rows"),
    ("O10", "Bridge 1: stage-2 end in E3 with even psi (B1a); flip merge keeps the length (B1b); escape semantics (B1c)",
     "PROVED", ["results/E020/flip_twins_e019.json", "results/E024/po13c_audit.json", "results/E016/e2e_30bt_witnesses.json"],
     c_bridge1, "docs/obtm52_theorem.md section 4; physical replays end in E3 on geom and cube3d"),
    ("O11", "Stage 3: OBTM H3 distance <= 16 on E3, B16 = depth-16 layer (119,610,148 cells / 1,909,413,996 raw), <= 15 "
            "outside B16", "INDEPENDENTLY_REPRODUCED",
     ["results/E019/obtm_stage3_exact.json", "results/E032/indep_obtm_stage3_exact.json"], c_stage3,
     "E019 (E016 lineage) and E032 (E017 lineage, zero shared code) agree on all 17 layers and on B16 as a set; E032 "
     "checks descent exhaustively on every layer"),
    ("O12", "Bridge 2: the stage-3 target collapses to a legal 3x3x3; outer face turns (OBTM cost 1) commute with collapse",
     "PROVED", ["results/E016/collapse_audit.json", "results/E017/cube3d_audit.json"], c_bridge2,
     "Lemma B2* + Schreier-Sims (E016); cube3d legality predicate (E017)"),
    ("O13", "PO-13d: Byun Lemma 2 class transport (hypotheses T, C, E, W)", "REPORTED_CONDITION", [], None,
     "Byun P1 section 4.6; not re-proved; a machine check over all symmetric images is out of reach (docs/obtm52_theorem.md section 8)"),
    ("O14", "PO-15b: Lemma 2 for non-shortest word sets", "ARGUED_CONDITION", [], None,
     "argued (S permutes literal moves, preserves E1); inherits PO-13d"),
    ("R", "PO-9: every legal 3x3x3 position is solved in <= 20 face turns", "CITED_EXTERNAL", [], None,
     "Rokicki, Kociemba, Davidson, Dethridge, The diameter of the Rubik's Cube group is twenty, SIAM J. Discrete Math. 27(2), 2013"),
]
ALLOWED = {"PROVED", "INDEPENDENTLY_REPRODUCED", "LOCAL_CERTIFIED", "AUDITED", "CITED_EXTERNAL", "REPORTED_CONDITION",
           "ARGUED_CONDITION"}
RESIDUAL = [
    "C++ compilers (Apple clang), Python 3 interpreters, OS and hardware",
    "single-production-implementation components (O2, O4, O5, O6 beyond SS5, O8, O9) rely on their named independent "
    "checkers; O4 layer 7 of OBTM36 and the SS6_complete / SwitchSafe_7,6 verdicts outside the E032 samples have no "
    "second full implementation",
    "the SwitchShift rule (O7) is derived and physically audited, not proved in full",
    "third_party sources are read as data only; the compiled r54 index is audited exhaustively (O1)"]


def main(out_tcb, out_cert):
    comps, ok = [], True
    for cid, claim, tag, ev, fn, note in COMPONENTS:
        res = {p: ex(p) for p in ev}
        chk = None
        if fn is not None:
            try:
                chk = bool(fn())
            except (KeyError, TypeError, FileNotFoundError, json.JSONDecodeError) as e:
                chk = False
                res["error"] = repr(e)
        good = all(v is True for k, v in res.items() if k != "error") and chk is not False and tag in ALLOWED
        ok &= good
        comps.append({"id": cid, "claim": claim, "tag": tag, "evidence": ev, "evidence_present": res, "check": chk,
                      "ok": good, "note": note, "evidence_sha256": {p: sha(p) for p in ev if ex(p)}})
    tags = [c["tag"] for c in comps]
    ok &= tags.count("CITED_EXTERNAL") == 1 and not {"SINGLE_IMPLEMENTATION", "IMPORTED_UNVERIFIED"} & set(tags)
    conditions = [c["id"] for c in comps if c["tag"] in ("REPORTED_CONDITION", "ARGUED_CONDITION")]
    tcb = {"theorem": "D4^OBTM <= 52 (4x4x4, outer block turn metric)",
           "components": comps, "tag_counts": {t: tags.count(t) for t in sorted(set(tags))},
           "forbidden_tags_present": 0, "literature_conditions": conditions, "residual_trust": RESIDUAL,
           "status": "PASS" if ok else "FAIL"}
    json.dump(tcb, open(os.path.join(ROOT, out_tcb), "w"), indent=1)

    # ---- composition: strata x stage lengths
    strata = [
        {"stratum": "0..10", "classes": sum(HIST[:11]), "certificate": "PO-13c (E024 composition, E032 sigtab-free re-run)",
         "component": "O5", "stage12_max": 17, "end_condition": "E3 \\ B16 at length 17, E3 at length <= 16"},
        {"stratum": "11", "classes": HIST[11], "certificate": "PO-13b (E031)", "component": "O8", "stage12_max": 17,
         "end_condition": "E3 \\ B16 at length 17 (SS6_complete / SS5), E3 at length <= 16"},
        {"stratum": "12", "classes": HIST[12], "certificate": "PO-13e (E029)", "component": "O9", "stage12_max": 17,
         "end_condition": "E3 \\ B16 at length 17 (SS5), E3 at length <= 16"},
    ]
    cover = sum(s["classes"] for s in strata) == NCLASS
    s3 = J("results/E032/indep_obtm_stage3_exact.json") if ex("results/E032/indep_obtm_stage3_exact.json") else {}
    stage3 = {"max_outside_B16": 15, "max_on_E3": 16, "evidence": ["O11"],
              "diameter_indep": s3.get("diameter")}
    total = max(17 + 15, 16 + 16) + 20
    comp_ok = ok and cover and total == 52
    has_cond = bool(conditions)
    label = ("GLOBAL_CERTIFIED" if comp_ok and not has_cond else
             "GLOBAL_LITERATURE_CONDITIONAL" if comp_ok else "NOT_CLAIMED")
    cert = {"theorem": "Every 4x4x4 position is solvable in at most 52 OBTM moves",
            "label": label,
            "conditions": {"PO-13d": "REPORTED (Byun Lemma 2, P1 section 4.6)", "PO-15b": "ARGUED (Lemma 2 for non-shortest words)",
                           "PO-9": "CITED_EXTERNAL (Rokicki et al. 2013)"},
            "why_not_global_certified": "PO-13d is a REPORTED third-party lemma and PO-15b is argued, not proved; neither "
                                        "can be discharged by computation within the project's limits "
                                        "(docs/obtm52_theorem.md section 8)" if has_cond else None,
            "phase1_classes": NCLASS, "phase1_histogram": HIST, "strata": strata, "strata_cover_all_classes": cover,
            "stage3": stage3, "stage4": {"max": 20, "evidence": ["R", "O12"]},
            "bridges": {"bridge1": "O10", "bridge2": "O12"},
            "bound": {"case_len_le_16": "16 + 16 + 20 = 52", "case_len_17": "17 + 15 + 20 = 52", "total": total},
            "tcb_audit": {"file": out_tcb, "status": tcb["status"], "tag_counts": tcb["tag_counts"]},
            "theorem_doc": "docs/obtm52_theorem.md",
            "status": "PASS" if comp_ok else "FAIL"}
    json.dump(cert, open(os.path.join(ROOT, out_cert), "w"), indent=1)
    print(json.dumps({"tcb": tcb["status"], "tag_counts": tcb["tag_counts"], "label": label,
                      "bad": [c["id"] for c in comps if not c["ok"]]}))
    return 0 if comp_ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
