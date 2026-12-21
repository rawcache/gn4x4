#!/usr/bin/env python3
"""E036: trusted-computing-base audit and global composition of D4^OBTM <= 52 after the zero-SAMPLED closeout.

    e036_tcb_audit.py <out_tcb.json> <out_certificate.json>

Same components, evidence checks, strata and label rule as scripts/e035_tcb_audit.py (imported, not copied; it imports
e034 / e032 in turn), with the E036 changes:
  O4  stage-2 tables Good_0..7^OBTM36   LOCAL_CERTIFIED -> INDEPENDENTLY_REPRODUCED
      clean-room C++ generator build/e036/indep_obtm36_stage2 (own sticker geometry, no shared code) reproduces every
      layer 0..7 of all 6 codes as exact sets and every E020 file bit for bit (results/E036/indep_stage2_obtm36.json)
  O6  B16-safe families SS5 / SS6* / SwitchSafe_7,6   LOCAL_CERTIFIED -> INDEPENDENTLY_REPRODUCED
      indep_switch_verify (zero shared code with switch_stream) on EVERY admitted layer-6 mask of SS6* (6 codes) and
      every layer-7 SwitchSafe_7 mask used by the depth-1 closures; 0 verdict / survivor-count mismatches, every
      recorded witness replayed, families rebuilt exactly (results/E036/indep_switch_complete.json); SS5 was already
      complete in E032
  O10 / O12  PROVED (unchanged); Appendix C facts F23-F26 now checked by a second clean-room program
      (results/E036/indep_bridge_facts.json, 0 mismatches against results/E035/bridge_facts.json); the end-to-end
      physical test (results/E036/e2e_physical_test.json) is a regression on top
  O2 / O8 / O9  LOCAL_CERTIFIED (unchanged), re-run on full data with the hardened E035 binaries
      (results/E036/hardened_closeout.json)
Expected tags: 6 PROVED, 6 INDEPENDENTLY_REPRODUCED, 4 LOCAL_CERTIFIED, 1 CITED_EXTERNAL; no second-implementation
check is SAMPLED and no component rests on a single implementation.  results/E032..E035 are read, never written."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e035_tcb_audit as F  # noqa: E402

E, T = F.E, F.T
ROOT, J, ex = E.ROOT, E.J, E.ex
S2 = "results/E036/indep_stage2_obtm36.json"
BF2 = "results/E036/indep_bridge_facts.json"
SW = "results/E036/indep_switch_complete.json"
HC = "results/E036/hardened_closeout.json"
E2E = "results/E036/e2e_physical_test.json"
OUT_FORBIDDEN = ("results/E032/", "results/E033/", "results/E034/", "results/E035/")
EXPECT = {"PROVED": 6, "INDEPENDENTLY_REPRODUCED": 6, "LOCAL_CERTIFIED": 4, "CITED_EXTERNAL": 1}


def c_stage2():
    d = J(S2)
    t = d["totals"]
    return (T.c_good() and d["status"] == "PASS" and d["seed_lines_equal"] is True and t["layers_compared"] == 48
            and t["layers_equal"] == 48 and t["files_bit_for_bit"] == 48 and t["missing_masks"] == 0
            and t["extra_masks"] == 0 and set(d["layer7"]) == {"0", "18", "28", "46", "54", "56"}
            and all(v["missing"] == 0 and v["extra"] == 0 for v in d["layer7"].values()))


def c_bridge_indep():
    d = J(BF2)
    c = d["comparison"]
    return (F.c_bridge_facts() and d["status"] == "PASS" and d["sigtab_opened"] is False
            and all(d["checks_pass"].values()) and c["mismatches"] == 0 and c["fields_compared"] >= 30
            and d["C_seed_centre_entry"]["cases"] == 117600
            and d["C_seed_centre_entry"]["cases_entering_E3_after_some_rotation"] == 117600
            and d["E_collapse_commutation"]["outer_face_turn_checks"] == 1728
            and d["E_collapse_commutation"]["rotation_checks"] == 2304
            and d["E_collapse_commutation"]["outer_violations"] == 0
            and d["E_collapse_commutation"]["rotation_violations"] == 0)


def c_e2e():
    d = J(E2E)
    return d["status"] == "PASS" and d["passed"] == d["scrambles"] >= 1000 and d["max_stage12_cost"] <= 17 \
        and d["cost17_b16_hits"] == 0


def c_switch():
    d = J(SW)
    t = d["totals"]
    return (T.c_switch() and d["status"] == "PASS" and t["masks"] == t["masks_in_scope"] and t["errors"] == 0
            and t["verdict_mismatches"] == 0 and t["survivor_count_mismatches"] == 0 and t["masks_without_reference"] == 0
            and t["undischarged_in_scope"] == 0 and t["switch_witnesses_checked"] == t["switch_witnesses_reproduced"] > 0
            and t["shards_pass"] == t["shards"] and all(v["equal"] for v in d["family_rebuild"].values()))


def c_closeout():
    d = J(HC)
    return d["status"] == "PASS" and all(v["status"] == "PASS" for v in d["steps"].values())


_ids = {c[0]: c for c in T.COMPONENTS}
_o4, _o6 = _ids["O4"], _ids["O6"]
E.UPDATE["O4"] = (_o4[1], "INDEPENDENTLY_REPRODUCED", list(_o4[3]) + [S2], c_stage2,
                  "clean-room C++ generator build/e036/indep_obtm36_stage2 (own 96-sticker geometry, TPR numbering fitted "
                  "uniquely from raw move tables, zero shared code with p2_obtm36) reproduces Good_0..7 of all 6 codes as "
                  "exact sets and all 48 E020 files bit for bit, layer 7 included (scripts/e036_stage2_compare.py); "
                  "earlier: MOVE2 subset equal to E008 (42/42), rotation covariance")
E.UPDATE["O6"] = ("B16-safe families SS5 / SS6* (SS6_complete) / SwitchSafe_7,6: switch verdicts",
                  "INDEPENDENTLY_REPRODUCED", list(_o6[3]) + [SW], c_switch,
                  "SS5 (E032) and every admitted layer-6 mask of SS6* plus every SwitchSafe_7 mask used by the depth-1 "
                  "closures (E036) re-verified by indep_switch_verify (zero shared code with switch_stream): verdicts and "
                  "survivor counts equal, every recorded witness replayed, family files rebuilt exactly; UNSAFE masks are "
                  "outside every family, so leaving them out is conservative")
_o10 = E.UPDATE["O10"]
E.UPDATE["O10"] = (_o10[0], _o10[1], _o10[2] + [BF2, E2E], lambda: _o10[3]() and c_bridge_indep() and c_e2e(),
                   _o10[4] + "; F23-F26 re-derived by a second clean-room program (E036, 0 mismatches); end-to-end "
                   "physical test of 1,000 scrambles (E036) as regression")
_o12 = E.UPDATE["O12"]
E.UPDATE["O12"] = (_o12[0], _o12[1], _o12[2] + [BF2], lambda: _o12[3]() and c_bridge_indep(),
                   _o12[4] + "; F24-F26 also checked by the second clean-room program (E036)")
for cid, extra in (("O2", "; E036: po13c_nosigtab (hardened E035 build) re-run through depth 10 on the full table"),
                   ("O8", "; E036: secondary anchor B(18,1) re-enumerated by bset_indep_enum, byte-identical"),
                   ("O9", "; E036: hardened d12_cert_verify census + check on all 17,470 certificates")):
    c = E.UPDATE.get(cid) or _ids[cid][1:]
    E.UPDATE[cid] = (c[0], c[1], list(c[2]) + [HC], (lambda f: lambda: f() and c_closeout())(c[3]), c[4] + extra)

E.RESIDUAL = [
    "C++ compilers (Apple clang), Python 3 interpreters, OS and hardware",
    "the LOCAL_CERTIFIED components (O2, O5, O8, O9) are exhaustive production runs, each re-checked in full by an "
    "independent checker (O2: second descent run and census; O5: second peeler and Python replay of every removal; "
    "O8 / O9: independent verifier on every row), not by a second production implementation",
    "Theorem T1, Lemma D, Lemma SS and the Appendix A-C proofs are author-written and not yet independently reviewed",
    "third_party sources are read as data only; the compiled r54 index is audited exhaustively (O1)"]


def main(out_tcb, out_cert):
    for p in (out_tcb, out_cert):
        if any(os.path.normpath(p).startswith(os.path.normpath(f)) for f in OUT_FORBIDDEN):
            sys.exit(f"refusing to write {p}: results/E032..E035 are immutable")
    rc = E.main(out_tcb, out_cert)
    tcb_p, cert_p = os.path.join(ROOT, out_tcb), os.path.join(ROOT, out_cert)
    tcb, cert = json.load(open(tcb_p)), json.load(open(cert_p))
    tcb["session"] = "33 / E036"
    tcb["supersedes"] = ("results/E035/obtm52_proof_tcb_audit.json (O4, O6 LOCAL_CERTIFIED there; kept as the record); "
                         "results/E034 and results/E032 audits (records)")
    sic = {
        "SS5 (O6)": "FULL (indep_switch_verify, E032)",
        "SS6* admitted layer 6, all 6 codes (O6)": "FULL (indep_switch_verify, E036)",
        "SwitchSafe_7 / SwitchSafe_6 used by the depth-1 closures (O6)": "FULL (indep_switch_verify, E036)",
        "OBTM36 layers 0-7, all 6 codes (O4)": "FULL (build/e036/indep_obtm36_stage2, E036; bit for bit)",
        "stage 3 (O11)": "FULL (E019 and E032, zero shared code)",
        "depth 11 / 12 rows (O8, O9)": "FULL (independent C++ checker on every row)",
        "E034 finite facts F1-F19 (O15)": "FULL (scripts/e035_indep_transport_check.py, zero shared code)",
        "Appendix C facts F20-F22": "FULL (both transport checkers)",
        "Appendix C facts F23-F26": "FULL (scripts/e035_bridge_facts.py and scripts/e036_indep_bridge_facts.py, zero "
                                    "shared code)"}
    tcb["second_implementation_checks"] = sic
    tcb["sampled_second_implementation_checks"] = sum("SAMPLED" in v for v in sic.values())
    tcb["single_implementation_components"] = [k for k, v in sic.items() if v.startswith("NONE")]
    tcb["regressions"] = {"end-to-end physical test": E2E}
    ok = (tcb["tag_counts"] == EXPECT and tcb["status"] == "PASS" and tcb["sampled_second_implementation_checks"] == 0
          and tcb["single_implementation_components"] == [])
    if not ok:
        tcb["status"] = "FAIL"
        rc = 1
    json.dump(tcb, open(tcb_p, "w"), indent=1)
    cert["discharged_conditions"]["self-containment"] = "PROVED (E035, paper Appendix C: Bridges 1 and 2 from the 96-sticker model)"
    cert["transport"]["second_implementation"] = F.IT
    cert["tcb_audit"]["tag_counts"] = tcb["tag_counts"]
    cert["tcb_audit"]["status"] = tcb["status"]
    cert["tcb_audit"]["sampled_second_implementation_checks"] = tcb["sampled_second_implementation_checks"]
    cert["nature"] = ("author-reported computer-assisted proof; GLOBAL_CERTIFIED is the author's classification under "
                      "the project label rule; independent reproduction and peer review remain open and are invited")
    if tcb["status"] != "PASS":
        cert["status"] = "FAIL"
    json.dump(cert, open(cert_p, "w"), indent=1)
    print(json.dumps({"e036_tcb": tcb["status"], "tag_counts": tcb["tag_counts"], "label": cert["label"],
                      "sampled": tcb["sampled_second_implementation_checks"]}))
    return 0 if rc == 0 and cert["label"] == "GLOBAL_CERTIFIED" and tcb["status"] == "PASS" else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
