"""Evaluate the outputs of verify_bt50_quick.sh against the recorded, verified results shipped in results/.

    python3 -I scripts/rel_quick_checks.py <step> <outdir>
steps: s3coord | bfs7 | good | b7 | junction | refusal | r54small | recorded | zenodo
An unstaged archive reports SKIP. Other checks exit 0 (PASS) or 1 (FAIL).  Standard library only."""
import hashlib
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODES = [0, 18, 28, 46, 54, 56]


def R(rel):
    with open(os.path.join(ROOT, rel)) as f:
        return json.load(f)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def done(step, ok, **kw):
    print(json.dumps(dict(step=step, status="PASS" if ok else "FAIL", **kw)))
    sys.exit(0 if ok else 1)


def main(step, out):
    exp = R("data/expected_sha256.json")
    if step == "s3coord":
        got = {f: sha(os.path.join(out, "s3coord", f)) for f in exp["s3coord"]}
        bad = [f for f in got if got[f] != exp["s3coord"][f]]
        done(step, not bad and R(os.path.join(out, "s3coord", "audit.json")).get("status", "PASS") == "PASS",
             files=len(got), mismatched=bad)
    if step == "bfs7":
        o = R(os.path.join(out, "bfs7.json"))
        ref = {x["depth"]: x for x in R("results/E016/bt_stage3_exact.json")["layers"]}
        L = sorted(o["layers"], key=lambda x: x["depth"])
        ok = [(x["cells"], x["raw"]) for x in L] == [(ref[d]["cells"], ref[d]["raw"]) for d in range(8)]
        done(step, ok and o["mutation"]["caught"] == "5/5", layers=len(L), mutation=o["mutation"]["caught"])
    if step == "good":
        si = R("results/E017/stage12_inputs.json")
        bad = []
        for c in CODES:
            if sha(os.path.join(out, "good_bt/d6", f"good_masks_code{c}.txt")) != \
                    si["good6_sha256"][f"artifacts/E012/good_bt/d6/good_masks_code{c}.txt"]:
                bad.append(f"d6/{c}")
            if sha(os.path.join(out, "good_indep/d7", f"good_masks_code{c}.txt")) != \
                    si["e014_indep_p2_bt_record"]["good7_files_sha256"][str(c)]:
                bad.append(f"d7/{c}")
        ind = R(os.path.join(out, "indep_p2_bt.json"))
        done(step, not bad and ind.get("status") == "PASS" and ind.get("good_0_6_files_equal_E012") == "42/42",
             good6_7_files_checked=12, mismatched=bad,
             indep_vs_p2bfs=ind.get("good_0_6_files_equal_E012"))
    if step == "b7":
        v = {c: R(os.path.join(out, f"b7_{c}.json")) for c in CODES}
        verd = {c: v[c].get("verdict") for c in CODES}
        core = {c: v[c]["peel"]["core"] for c in CODES}
        done(step, all(x == "UNSAT_PC" for x in verd.values()), verdicts=verd, cores=core)
    if step == "junction":
        o = R(os.path.join(out, "junction.json"))
        k = R(os.path.join(out, "keys56.json"))
        rec = R("results/E017/junction_e2e_witnesses.json")["depth15_keys56_cube3d"]
        kk = k["keys56"] if isinstance(k, dict) else k
        same = sorted(map(tuple, kk)) == sorted(map(tuple, rec))
        done(step, o["status"] == "PASS" and o["pass"] == o["scenarios"] == 42336 and o["max_W_total"] <= 30 and same,
             scenarios=o["scenarios"], passed=o["pass"], max_total=o["max_W_total"], keys56_equal_recorded=same)
    if step == "refusal":
        exe = os.path.join(ROOT, "build/verify_bt10_nosigtab")
        r1 = subprocess.run([exe, "a", "b", "c", "d", "x/sigtab.bin", "x", "y", "z", "1", os.devnull],
                            capture_output=True, text=True)
        r2 = subprocess.run([exe, "a", "b", "c", "d", "artifacts/E017/cube3d_tables/r54/targets_cube3d.txt",
                             "results/E012/x.txt", "y", "z", "1", os.devnull], capture_output=True, text=True, cwd=ROOT)
        ok = r1.returncode == 3 and "sigtab input refused" in r1.stderr and r2.returncode == 3 and \
            "cube3d-derived" in r2.stderr
        done(step, ok, sigtab_refused=r1.returncode == 3, non_cube3d_table_refused=r2.returncode == 3)
    if step == "r54small":
        o = R(os.path.join(out, "r54small.json"))
        ok = o["ids_hit_twice"] + o["dense_id_not_constant_on_own_orbit"] + o["oh_invariance_violations"] == 0 and \
            o["own_orbits"] == o["ids_hit_popcount"] and o["target_ids"] == [0, 8, 14, 18]
        done(step, ok, own_orbits=o["own_orbits"], target_ids=o["target_ids"])
    if step == "recorded":
        bad = []
        for line in open(os.path.join(ROOT, "RELEASE_MANIFEST.sha256")):
            h, p = line.rstrip("\n").split("  ", 1)
            if sha(os.path.join(ROOT, p)) != h:
                bad.append(p)
        tcb = R("results/E017/proof_tcb_audit.json")
        st = {f: R(f).get("status") for f in (
            "results/E012/bt_phase1_exact.json", "results/E017/bellman_cube3d_full.json",
            "results/E017/r54_bijection_audit.json", "results/E017/bt10_nosigtab.json",
            "results/E017/indep_bt_stage3_exact.json", "results/E016/bt_stage3_exact.json",
            "results/E017/junction_e2e_witnesses.json", "results/E016/collapse_audit.json",
            "results/E016/d15_neighbors_replay.json", "results/E017/cube3d_audit.json")}
        st.pop("results/E012/bt_phase1_exact.json")
        ok = not bad and all(v == "PASS" for v in st.values()) and tcb["status"] == "PASS" and \
            tcb["tag_counts"] == {"PROVED": 6, "INDEPENDENTLY_REPRODUCED": 8, "CITED_EXTERNAL": 1}
        done(step, ok, manifest_mismatches=bad, recorded_status_pass=sum(v == "PASS" for v in st.values()),
             tcb=tcb["tag_counts"])
    if step == "zenodo":
        z = os.path.join(ROOT, "zenodo_staging", "files")
        sums = [l.rstrip("\n").split("  ", 1) for l in open(os.path.join(ROOT, "zenodo_staging", "SHA256SUMS.txt"))
                if l.strip() and not l.startswith("#")]
        present = [(h, p) for h, p in sums if os.path.exists(os.path.join(z, p))]
        if not present:
            print(json.dumps(dict(step=step, status="SKIP", listed=len(sums), staged_present=0,
                                  note="Archive absent. Quick audit only.")))
            return
        bad = [p for h, p in present if sha(os.path.join(z, p)) != h]
        done(step, not bad and len(present) == len(sums), listed=len(sums), staged_present=len(present), mismatched=bad,
             note="When staging the archive, extract every listed file.")
    raise SystemExit(f"unknown step {step}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "")
