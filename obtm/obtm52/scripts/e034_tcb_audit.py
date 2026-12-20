#!/usr/bin/env python3
"""E034-3: trusted-computing-base audit and global composition of D4^OBTM <= 52 after E034.

    e034_tcb_audit.py <out_tcb.json> <out_certificate.json>

Same components, evidence checks, tags and label rule as scripts/e032_tcb_audit.py (imported, not copied), with the E034
changes:
  O7  SwitchShift rule              AUDITED            -> PROVED (Lemma SS, docs/e034_obtm_transport_math.md section 6)
  O10 Bridge 1                      PROVED             -> PROVED (B1a restated with "some rotation", section 5)
  O13 PO-13d class transport        REPORTED_CONDITION -> PROVED (Theorem T1, Corollary T1.1, Lemma D)
  O14 PO-15b non-shortest words     ARGUED_CONDITION   -> PROVED (Corollary T1.2)
  O15 E034 finite hypotheses        new, LOCAL_CERTIFIED (exhaustive; results/E034/obtm_transport_check.json and
                                    results/E034/e3_r_d4h_invariance.json, re-read field by field here)
The label rule is unchanged: GLOBAL_CERTIFIED iff the composition is complete, every component check passes, there is
no REPORTED / ARGUED condition and Rokicki et al. 2013 (PO-9) is the single CITED_EXTERNAL component.  The residual
trust list keeps every single-implementation and SAMPLED item of E032 (it does not shrink because of E034)."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e032_tcb_audit as T  # noqa: E402

ROOT = T.ROOT
J, ex, sha = T.J, T.ex, T.sha
NOTE = "docs/e034_obtm_transport_math.md"


def c_e034():
    a = J("results/E034/obtm_transport_check.json")
    e = J("results/E034/e3_r_d4h_invariance.json")
    A, B, D, Tp = (a["a_alphabet_and_squares"], a["b_targets_frames_parity"], a["d_H3_and_flip_merge"],
                   a["T_physical_realisation"])
    fam = {k: v for k, v in a["c_family_covariance"].items() if isinstance(v, dict)}
    s = e["summary"]
    return (a["status"] == "PASS" and e["status"] == "PASS" and a["sigtab_opened"] is False and e["sigtab_opened"] is False
            and A["conj_bijection_on_36_obtm"] == "48/48" and A["r54_squares_kprime_eq_k_unique"] == "1728/1728"
            and A["r54_squares_bijective_per_k"] == "48/48" and A["r54_squares_parity_equal"] == "1728/1728"
            and A["r54_square_kprime_ne_k_are_exactly_wide_x48"] is True
            and A["cube3d_conjugate_equals_sigma_inverse"] == "1728/1728"
            and A["obtm36_cover_36_up_to_rotation"] == "36/36" and A["obtm36_closed_up_to_rotation_under"] == "48/48"
            and B["target_images_are_targets"] == "864/864" and B["sym_wing_actions_even"] == "48/48"
            and B["target_frames_rho_even"] == "18/18" and B["frame_change_Phi_in_D4h_wing_actions"] == "864/864"
            and B["frame_change_distinct_maps"] == 16
            and len(fam) == 13 and all(v["covariant"] == "864/864" and v["symmetric_difference_masks"] == 0 for v in fam.values())
            and D["H3_OBTM_closed_under_D4h"] == "16/16" and D["H3_OBTM_closed_symmetries_equal_D4h"] is True
            and D["flip_merge_square_in_H3_D4h_rotations"] == "128/128"
            and D["flip_merge_square_in_H3_all_rotations"] == "384/384"
            and Tp["g_k_bijective"] is True and Tp["mu"]["in_D4h"] is True and Tp["mu_fixes_colour_pairs"] is True
            and Tp["rotation_wing_actions_even"] == "24/24"
            and s["E3_invariant"] == "16/16" and s["R_invariant"] == "16/16" and s["C3_membership_violations"] == 0
            and s["centre_key_checks"] == 10976000 and s["reflections"] == 8
            and a["checks_pass"].get("K") is True and ex(NOTE))


def c_shift():
    return T.c_shift() and c_e034() and J("results/E034/obtm_transport_check.json")["checks_pass"]["SS"] is True


UPDATE = {
    "O7": ("SwitchShift rule (key of the rescue cut's end from key(Y1) and h)", "PROVED",
           ["results/E022/switch_shift_audit.json", "results/E022/switch_phys_check.json",
            "results/E025/po13c_switch_targeted.json", "results/E034/obtm_transport_check.json", NOTE], c_shift,
           "Lemma SS (docs/e034_obtm_transport_math.md section 6): relabelling invariance, pairing src^-1 pi src, K4 "
           "normal form commutes with the position map, D(Y1 h) = D(Y1) o beta, alpha = beta form; regressions: E022 "
           "2,000 physical cases, E025 20 cubes, E034 1,200 literal replays; implemented twice (alpha / beta)"),
    "O10": ("Bridge 1: stage-2 end in E3 with even psi for some free rotation (B1a, restated in E034); flip merge "
            "keeps the length (B1b); escape semantics (B1c)", "PROVED",
            ["results/E020/flip_twins_e019.json", "results/E024/po13c_audit.json", "results/E016/e2e_30bt_witnesses.json",
             NOTE], lambda: T.c_bridge1() and ex(NOTE),
            "docs/obtm52_theorem.md section 4 and docs/e034_obtm_transport_math.md section 5; physical replays end in E3"),
    "O13": ("PO-13d: class transport (a representative's certificate applies to every raw state of its class)", "PROVED",
            ["results/E034/obtm_transport_check.json", "results/E034/e3_r_d4h_invariance.json", NOTE], c_e034,
            "Theorem T1 + Corollary T1.1 + Lemma D (docs/e034_obtm_transport_math.md sections 2-3): physical "
            "realisation T_k(X) = H^-1 X g_k, word transport of equal cost, D4h invariance of E3 / R / d3 / B16; "
            "finite hypotheses exhaustive (O15)"),
    "O14": ("PO-15b: transport for non-shortest phase-1 word sets", "PROVED",
            ["results/E034/obtm_transport_check.json", NOTE], c_e034,
            "Corollary T1.2: T1 makes no assumption on word length, shortness or shape; coverage form T1-R (any fixed "
            "length) checked with squares 1728/1728, targets 864/864, 13 families 864/864"),
}
O15 = ("O15", "E034 finite hypotheses of T1 / Lemma D / Lemma SS: O_h closure of the 36 moves, r54 squares (k' = k), "
              "realisation g_k, mu, rotation wing parity, encoding complement invariance, targets and frames, 13 family "
              "covariances, H3_OBTM D4h closure, flip merge, E3 / R key-level D4h invariance (10,976,000 centre-key checks)",
       "LOCAL_CERTIFIED", ["results/E034/obtm_transport_check.json", "results/E034/e3_r_d4h_invariance.json"], c_e034,
       "scripts/e034_transport_check.py, exhaustive on finite sets (cube3d 96-sticker model, r54 text tables, G4OBTM1, "
       "sym_tables, family files); cross-checked against E017 / E021 / E027 / E028 records; random replays are "
       "regressions only")

RESIDUAL = [
    "C++ compilers (Apple clang), Python 3 interpreters, OS and hardware",
    "single-production-implementation components (O2, O4, O5, O6 beyond SS5, O8, O9) rely on their named independent "
    "checkers; O4 layer 7 of OBTM36 and the SS6_complete / SwitchSafe_7,6 verdicts outside the E032 samples have no "
    "second full implementation (second-implementation checks SAMPLED)",
    "the engines implementing the SwitchShift rule (alpha form in switch_stream, beta form in indep_switch_verify) are "
    "computations (O6); the rule itself is proved (Lemma SS)",
    "Theorem T1, Lemma D and Lemma SS are author-written proofs (docs/e034_obtm_transport_math.md), not yet "
    "independently reviewed",
    "the E034 finite checks (O15) run in one Python implementation on the cube3d model; several of their facts were "
    "earlier checked by other programs (E017 O_h closure of the 81 BT moves, E021 / E027 / E028 engine self-tests)",
    "third_party sources are read as data only; the compiled r54 index is audited exhaustively (O1)"]


def main(out_tcb, out_cert):
    comps_def = []
    for cid, claim, tag, ev, fn, note in T.COMPONENTS:
        if cid in UPDATE:
            claim, tag, ev, fn, note = UPDATE[cid]
        comps_def.append((cid, claim, tag, ev, fn, note))
        if cid == "O14":
            comps_def.append(O15)
    comps, ok = [], True
    for cid, claim, tag, ev, fn, note in comps_def:
        res = {p: ex(p) for p in ev}
        chk = None
        if fn is not None:
            try:
                chk = bool(fn())
            except (KeyError, TypeError, FileNotFoundError, json.JSONDecodeError) as e:
                chk = False
                res["error"] = repr(e)
        good = all(v is True for k, v in res.items() if k != "error") and chk is not False and tag in T.ALLOWED
        ok &= good
        comps.append({"id": cid, "claim": claim, "tag": tag, "evidence": ev, "evidence_present": res, "check": chk,
                      "ok": good, "note": note, "evidence_sha256": {p: sha(p) for p in ev if ex(p)}})
    tags = [c["tag"] for c in comps]
    ok &= tags.count("CITED_EXTERNAL") == 1 and not {"SINGLE_IMPLEMENTATION", "IMPORTED_UNVERIFIED"} & set(tags)
    conditions = [c["id"] for c in comps if c["tag"] in ("REPORTED_CONDITION", "ARGUED_CONDITION")]
    tcb = {"theorem": "D4^OBTM <= 52 (4x4x4, outer block turn metric)", "session": "31 / E034",
           "supersedes": "results/E032/obtm52_proof_tcb_audit.json (kept as the record of the conditional label)",
           "components": comps, "tag_counts": {t: tags.count(t) for t in sorted(set(tags))},
           "forbidden_tags_present": 0, "literature_conditions": conditions,
           "cited_external": [c["id"] for c in comps if c["tag"] == "CITED_EXTERNAL"],
           "second_implementation_checks": {
               "SS5 (O6)": "FULL (indep_switch_verify, zero shared code)",
               "SS6_complete, SwitchSafe_7/6 (O6)": "SAMPLED (350/350 SS6, 200/200 SwitchSafe_7 code 0, E032)",
               "OBTM36 layers 0-6 (O4)": "FULL for the MOVE2 subset (E008, 42/42 files); rotation covariance",
               "OBTM36 layer 7 (O4)": "NONE (single implementation; B=6 / B=7 runs agree on layers <= 6)",
               "stage 3 (O11)": "FULL (E019 and E032, zero shared code)",
               "depth 11 / 12 rows (O8, O9)": "FULL (independent C++ checker on every row)"},
           "residual_trust": RESIDUAL, "status": "PASS" if ok else "FAIL"}
    json.dump(tcb, open(os.path.join(ROOT, out_tcb), "w"), indent=1)

    strata = [
        {"stratum": "0..10", "classes": sum(T.HIST[:11]), "certificate": "PO-13c (E024 composition, E032 sigtab-free "
         "re-run), transported class by class by Corollary T1.1", "component": "O5", "stage12_max": 17,
         "end_condition": "E3 \\ B16 at length 17, E3 at length <= 16"},
        {"stratum": "11", "classes": T.HIST[11], "certificate": "PO-13b (E031), transported by Corollaries T1.1-T1.2",
         "component": "O8", "stage12_max": 17,
         "end_condition": "E3 \\ B16 at length 17 (SS6_complete / SS5), E3 at length <= 16"},
        {"stratum": "12", "classes": T.HIST[12], "certificate": "PO-13e (E029), transported by Corollaries T1.1-T1.2",
         "component": "O9", "stage12_max": 17, "end_condition": "E3 \\ B16 at length 17 (SS5), E3 at length <= 16"},
    ]
    cover = sum(s["classes"] for s in strata) == T.NCLASS
    s3 = J("results/E032/indep_obtm_stage3_exact.json") if ex("results/E032/indep_obtm_stage3_exact.json") else {}
    stage3 = {"max_outside_B16": 15, "max_on_E3": 16, "evidence": ["O11"], "diameter_indep": s3.get("diameter")}
    total = max(17 + 15, 16 + 16) + 20
    comp_ok = ok and cover and total == 52
    has_cond = bool(conditions)
    label = ("GLOBAL_CERTIFIED" if comp_ok and not has_cond else
             "GLOBAL_LITERATURE_CONDITIONAL" if comp_ok else "NOT_CLAIMED")
    cert = {"theorem": "Every 4x4x4 position is solvable in at most 52 OBTM moves", "label": label,
            "label_rule": "GLOBAL_CERTIFIED iff composition complete, every component check passes, no REPORTED / "
                          "ARGUED condition, PO-9 the single CITED_EXTERNAL component (as for BT <= 50)",
            "external_citation": {"PO-9": "CITED_EXTERNAL (Rokicki, Kociemba, Davidson, Dethridge, SIAM J. Discrete "
                                          "Math. 27(2), 2013)"},
            "discharged_conditions": {"PO-13d": "PROVED (E034, Theorem T1 / Corollary T1.1)",
                                      "PO-15b": "PROVED (E034, Corollary T1.2)",
                                      "SwitchShift": "PROVED (E034, Lemma SS)"},
            "nature": "author-reported computer-assisted proof; independent review and reproduction invited",
            "transport": {"theorem": NOTE, "evidence": ["O13", "O14", "O15"]},
            "phase1_classes": T.NCLASS, "phase1_histogram": T.HIST, "strata": strata, "strata_cover_all_classes": cover,
            "stage3": stage3, "stage4": {"max": 20, "evidence": ["R", "O12"]},
            "bridges": {"bridge1": "O10", "bridge2": "O12"},
            "bound": {"case_len_le_16": "16 + 16 + 20 = 52", "case_len_17": "17 + 15 + 20 = 52", "total": total},
            "tcb_audit": {"file": out_tcb, "status": tcb["status"], "tag_counts": tcb["tag_counts"]},
            "theorem_doc": "docs/obtm52_theorem.md", "status": "PASS" if comp_ok else "FAIL"}
    json.dump(cert, open(os.path.join(ROOT, out_cert), "w"), indent=1)
    print(json.dumps({"tcb": tcb["status"], "tag_counts": tcb["tag_counts"], "label": label,
                      "bad": [c["id"] for c in comps if not c["ok"]]}))
    return 0 if comp_ok and label == "GLOBAL_CERTIFIED" else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
