#!/usr/bin/env python3
"""E035: trusted-computing-base audit and global composition of D4^OBTM <= 52 after the E035 audit hardening.

    e035_tcb_audit.py <out_tcb.json> <out_certificate.json>

Same components, evidence checks, tags, strata and label rule as scripts/e034_tcb_audit.py (imported, not copied; that
script imports scripts/e032_tcb_audit.py in turn), with the E035 changes:
  O15 E034 finite hypotheses     LOCAL_CERTIFIED -> INDEPENDENTLY_REPRODUCED
      a second, clean-room checker (scripts/e035_indep_transport_check.py, standard library only, no code shared with
      scripts/e034_transport_check.py) re-derives every fact F1-F19 exhaustively and agrees with both E034 records on
      every compared field (results/E035/indep_transport_check.json, agreement_with_E034: 0 mismatches)
  O10 Bridge 1, O12 Bridge 2     PROVED (unchanged) -- proofs now self-contained from the 96-sticker model
      (paper Appendix C); their finite facts F20-F26 are in results/E035/bridge_facts.json (F20-F22 also in the
      clean-room checker)
results/E032..E034 are read, never written.  The label rule is unchanged."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e034_tcb_audit as E  # noqa: E402

T = E.T
ROOT, J, ex = E.ROOT, E.J, E.ex
IT = "results/E035/indep_transport_check.json"
BF = "results/E035/bridge_facts.json"
OUT_FORBIDDEN = ("results/E032/", "results/E033/", "results/E034/")


def c_indep():
    d = J(IT)
    ag, nf = d["agreement_with_E034"], d["new_facts"]
    f9 = d["facts"]["F9"]
    return (E.c_e034() and d["status"] == "PASS" and d["sigtab_opened"] is False and d["failed_checks"] == []
            and ag["status"] == "PASS" and ag["n_mismatches"] == 0 and ag["mismatches"] == [] and ag["n_compared"] >= 290
            and f9["centre_key_checks"] == 10976000 and f9["C3_membership_violations"] == 0
            and all(v is True for v in d["e034_shaped_view"]["checks_pass"].values())
            and set(nf) >= {"F20", "F21", "F22"})


def c_bridge_facts():
    d = J(BF)
    return (d["status"] == "PASS" and d["sigtab_opened"] is False and all(d["checks_pass"].values())
            and d["A_wing_orbits_relabellings"]["relabellings_not_in_G"] == "4095/4095"
            and d["B_low_cut_legality"]["f_P0_H_low"] == 0
            and d["C_seed_centre_entry"]["cases_entering_E3_after_some_rotation"] == d["C_seed_centre_entry"]["cases"]
            and d["E_collapse_commutation"]["outer_violations"] == 0
            and d["E_collapse_commutation"]["rotation_violations"] == 0)


APPC = "paper/src/obtm52_paper.tex.in"
E.UPDATE["O10"] = (E.UPDATE["O10"][0], "PROVED", E.UPDATE["O10"][2] + [BF, APPC],
                   lambda: T.c_bridge1() and ex(E.NOTE) and c_bridge_facts(),
                   E.UPDATE["O10"][4] + "; self-contained proof from the 96-sticker model in paper Appendix C "
                   "(Lemmas L, tracking, actual cut, low cut, wing sign; Proposition C.entry), finite facts F20-F23")
_o12 = [c for c in T.COMPONENTS if c[0] == "O12"][0]
E.UPDATE["O12"] = (_o12[1], "PROVED", list(_o12[3]) + [BF, APPC], lambda: T.c_bridge2() and c_bridge_facts(),
                   _o12[5] + "; self-contained proof in paper Appendix C (Proposition C.b2): collapse well defined "
                   "(F20), K4 centre alignment (F24), commutation with outer face turns and rotations, corner actions, "
                   "even rotation flips (F25)")
E.O15 = ("O15", E.O15[1], "INDEPENDENTLY_REPRODUCED", E.O15[3] + [IT], c_indep,
         E.O15[5] + "; reproduced exactly by scripts/e035_indep_transport_check.py (clean-room, standard library only, "
         "zero shared code; refuses sigtab before opening any file), which agrees with both E034 records on every "
         "compared field (results/E035/indep_transport_check.json)")
E.RESIDUAL = [r for r in E.RESIDUAL if not r.startswith("the E034 finite checks (O15)")] + [
    "the E034 finite checks (O15) are reproduced by two implementations that share no code; both read the same raw "
    "inputs (r54 text tables, sym_tables, G4OBTM1, family files)",
    "the finite facts F23-F26 of paper Appendix C (seed centre entry, K4 alignment, collapse commutation, H3_OBTM "
    "definitions) run in one Python implementation (scripts/e035_bridge_facts.py); F20-F22 run in both checkers",
    "Appendix C and Appendix A proofs are author-written and not yet independently reviewed"]


def main(out_tcb, out_cert):
    for p in (out_tcb, out_cert):
        if any(os.path.normpath(p).startswith(os.path.normpath(f)) for f in OUT_FORBIDDEN):
            sys.exit(f"refusing to write {p}: results/E032..E034 are immutable")
    rc = E.main(out_tcb, out_cert)
    tcb_p, cert_p = os.path.join(ROOT, out_tcb), os.path.join(ROOT, out_cert)
    tcb, cert = json.load(open(tcb_p)), json.load(open(cert_p))
    tcb["session"] = "32 / E035"
    tcb["supersedes"] = ("results/E034/obtm52_proof_tcb_audit.json (O15 LOCAL_CERTIFIED there; kept as the record); "
                         "results/E032/obtm52_proof_tcb_audit.json (conditional label)")
    tcb["second_implementation_checks"]["E034 finite facts F1-F19 (O15)"] = (
        "FULL (scripts/e035_indep_transport_check.py, zero shared code; 0 mismatches against E034)")
    tcb["second_implementation_checks"]["Appendix C facts F20-F22"] = "FULL (both transport checkers)"
    tcb["second_implementation_checks"]["Appendix C facts F23-F26"] = "NONE (scripts/e035_bridge_facts.py only)"
    expect = {"PROVED": 6, "INDEPENDENTLY_REPRODUCED": 4, "LOCAL_CERTIFIED": 6, "CITED_EXTERNAL": 1}
    if tcb["tag_counts"] != expect or tcb["status"] != "PASS":
        tcb["status"] = "FAIL"
        rc = 1
    json.dump(tcb, open(tcb_p, "w"), indent=1)
    cert["discharged_conditions"]["self-containment"] = "PROVED (E035, paper Appendix C: Bridges 1 and 2 from the 96-sticker model)"
    cert["transport"]["second_implementation"] = IT
    cert["tcb_audit"]["tag_counts"] = tcb["tag_counts"]
    cert["tcb_audit"]["status"] = tcb["status"]
    cert["nature"] = ("author-reported computer-assisted proof; GLOBAL_CERTIFIED is the author's classification under "
                      "the project label rule; independent reproduction and peer review remain open and are invited")
    if tcb["status"] != "PASS":
        cert["status"] = "FAIL"
    json.dump(cert, open(cert_p, "w"), indent=1)
    print(json.dumps({"e035_tcb": tcb["status"], "tag_counts": tcb["tag_counts"], "label": cert["label"]}))
    return 0 if rc == 0 and cert["label"] == "GLOBAL_CERTIFIED" and tcb["status"] == "PASS" else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
