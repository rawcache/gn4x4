"""Evaluate the outputs of verify_obtm52_quick.sh against the recorded, verified results shipped in results/.

    python3 -I scripts/rel_quick_checks.py <step> <outdir>
steps: s3coord | bfs7 | bridge | d11audit | d11mutate | refusal | transport | tcb | recorded | paper | zenodo
Each step prints one JSON line and exits 0 (PASS) or 1 (FAIL).  Standard library only.

What these steps do NOT re-check (see README, 'What the quick audit covers'): the 3.2 GB phase-1 table and the
depth 0..10 descent, the 860,329,718 depth-11 dual certificates (pruned during production; only the 1-in-100
audit samples are kept), the residual and depth-12 certificates (their verifiers read the phase-1 table), the full
stage-3 searches and the switch-family scans.  Those are in verify_obtm52_full.sh."""
import hashlib
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LABEL = "GLOBAL_CERTIFIED"            # E034; the E032 certificate (GLOBAL_LITERATURE_CONDITIONAL) is kept as a record
TCB = {"PROVED": 6, "INDEPENDENTLY_REPRODUCED": 3, "LOCAL_CERTIFIED": 7, "CITED_EXTERNAL": 1}
# fields of the E034 records that depend on the run (time, output path), not on the checked facts
VOLATILE = {"seconds", "file"}


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k not in VOLATILE}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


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


def s3_layers():
    return sorted(R("results/E032/indep_obtm_stage3_exact.json")["layers"], key=lambda r: r["depth"])


def bridge_check(geom, coord):
    """psi = pi^-1: for each of the 20 OBTM H3 moves the E017 coordinate move (A, B) equals the inverse of the
    geom move (src, dst), read from the raw table text."""
    with open(geom) as f:
        gtok = f.read().split()

    def section(name):
        i = gtok.index(name)
        r, cc = int(gtok[i + 1]), int(gtok[i + 2])
        v = [int(x) for x in gtok[i + 3:i + 3 + r * cc]]
        return [v[k * cc:(k + 1) * cc] for k in range(r)]
    src, dst = section("mv_src_lo"), section("mv_dst_hi")
    with open(coord) as f:
        ctok = " ".join(line for line in f if not line.startswith("#")).split()
    k = ctok.index("MOVES") + 2
    A, B = [], []
    for _ in range(29):
        k += 4
        A.append([int(x) for x in ctok[k:k + 12]])
        k += 12
        B.append([int(x) for x in ctok[k:k + 12]])
        k += 12

    def inv(p):
        q = [0] * 12
        for a, b in enumerate(p):
            q[b] = a
        return q
    return sum(A[m] == inv(src[m]) and B[m] == inv(dst[m]) for m in range(20))


def main(step, out):
    exp = R("data/expected_sha256.json")
    if step == "s3coord":
        got = {f: sha(os.path.join(out, "s3coord", f)) for f in exp["s3coord"]}
        bad = [f for f in got if got[f] != exp["s3coord"][f]]
        done(step, not bad, files=len(got), mismatched=bad)
    if step == "bfs7":
        o = R(os.path.join(out, "bfs7.json"))
        ref = s3_layers()
        L = sorted(o["layers"], key=lambda x: x["depth"])
        ok = [(x["cells"], x["raw"]) for x in L] == [(r["cells"], r["raw"]) for r in ref[:8]]
        done(step, ok and o["status"] == "PASS" and o["mutation"]["caught"] == "5/5", layers=len(L),
             mutation=o["mutation"]["caught"])
    if step == "bridge":
        n = bridge_check(os.path.join(ROOT, "artifacts/E016/geom/geom_tables.txt"),
                         os.path.join(out, "s3coord", "s3coord.txt"))
        done(step, n == 20, moves_psi_equals_pi_inverse=f"{n}/20")
    if step == "d11audit":
        o = R(os.path.join(out, "d11_audit_hash.json"))
        rec = R("results/E031/d11_audit_hash_vs_cuts.json")
        ok = o["status"] == "PASS" and o["counts"] == {"VERIFIED": rec["certificates"]} and \
            o["by_status"] == rec["by_status"] and o["certificates"] == 10000 and \
            o["b46_0"] == 592 and o["b18_0"] == 995192
        done(step, ok, certificates=o["certificates"], verified=o["counts"].get("VERIFIED"), by_status=o["by_status"],
             recorded_by_status=rec["by_status"])
    if step == "d11mutate":
        o = R(os.path.join(out, "d11_mutate.json"))
        done(step, o["status"] == "PASS" and o["mutations_rejected"] == "5/5" and o["unmutated_verified"] == o["trials"],
             trials=o["trials"], mutations_rejected=o["mutations_rejected"])
    if step == "refusal":
        res = {}
        po = os.path.join(ROOT, "build/e032/po13c_nosigtab")
        for i, bad in enumerate((["x.nib", "artifacts/byun/sigtab.bin", "s.txt"], ["x.nib", "t.bin", "SIGTAB_tables.txt"])):
            o = os.path.join(out, f"refuse{i}.json")
            p = subprocess.run([po] + bad + ["1", "3", "1", "1", o], capture_output=True, text=True)
            res[f"po13c_nosigtab_{i}"] = p.returncode != 0 and "sigtab" in (p.stderr + p.stdout).lower() and \
                not os.path.exists(o)
        v = os.path.join(ROOT, "build/e031/d11_dual_verify_v3")
        p = subprocess.run([v, "check", "--mode", "hash", "--tab", "artifacts/byun/x.bin", "--threads", "1", "--out",
                            os.devnull], capture_output=True, text=True)
        res["d11_dual_verify_v3"] = p.returncode != 0 and "refusing" in p.stderr
        done(step, all(res.values()), refused=res)
    if step == "transport":
        res = {}
        for f in ("obtm_transport_check.json", "e3_r_d4h_invariance.json"):
            o, rec = R(os.path.join(out, f)), R(os.path.join("results/E034", f))
            res[f] = o.get("status") == "PASS" and o.get("sigtab_opened") is False and strip(o) == strip(rec)
        t = R(os.path.join(out, "e3_r_d4h_invariance.json"))["summary"]
        done(step, all(res.values()), equal_to_record=res, E3_invariant=t["E3_invariant"], R_invariant=t["R_invariant"],
             centre_key_checks=t["centre_key_checks"], C3_violations=t["C3_membership_violations"])
    if step == "tcb":
        o, c = R(os.path.join(out, "obtm52_proof_tcb_audit.json")), R(os.path.join(out, "obtm52_global_certificate.json"))
        rec = R("results/E034/obtm52_proof_tcb_audit.json")
        tags = {x["id"]: x["tag"] for x in o["components"]}
        ok = o["status"] == "PASS" and o["tag_counts"] == TCB and tags == {x["id"]: x["tag"] for x in rec["components"]} \
            and o["literature_conditions"] == [] and o["cited_external"] == ["R"] and c["label"] == LABEL \
            and c["status"] == "PASS" and sorted(c["external_citation"]) == ["PO-9"]
        done(step, ok, tag_counts=o["tag_counts"], label=c["label"], cited=sorted(c["external_citation"]),
             discharged=sorted(c["discharged_conditions"]))
    if step == "recorded":
        bad = []
        for line in open(os.path.join(ROOT, "RELEASE_MANIFEST.sha256")):
            h, p = line.rstrip("\n").split("  ", 1)
            if sha(os.path.join(ROOT, p)) != h:
                bad.append(p)
        st = {f: R(f).get("status") for f in (
            "results/E019/obtm_stage3_exact.json", "results/E028/clean_obtm_targets.json", "results/E028/b46_exact.json",
            "results/E029/b46_indep_enum.json", "results/E030/b18_exact.json", "results/E031/d11_full_certified.json",
            "results/E031/d11_census.json", "results/E031/d11_audit_hash_vs_cuts.json", "results/E031/d11_phys_replay.json",
            "results/E031/d11_residual_phys.json", "results/E032/po13c_nosigtab.json",
            "results/E032/indep_obtm_stage3_exact.json", "results/E032/b16_xmap.json",
            "results/E032/indep_switch_stream_audit.json", "results/E032/obtm_sigtab_free_audit.json",
            "results/E032/obtm52_proof_tcb_audit.json", "results/E032/obtm52_global_certificate.json",
            "results/E034/obtm_transport_check.json", "results/E034/e3_r_d4h_invariance.json",
            "results/E034/obtm52_proof_tcb_audit.json", "results/E034/obtm52_global_certificate.json")}
        d12 = R("results/E029/d12_full_certified.json")["status"]
        tcb = R("results/E034/obtm52_proof_tcb_audit.json")["tag_counts"]
        gc = R("results/E034/obtm52_global_certificate.json")
        gc32 = R("results/E032/obtm52_global_certificate.json")
        hist = gc["phase1_histogram"]
        s12 = max(s["stage12_max"] for s in gc["strata"])
        L = s3_layers()
        s3 = max(r["depth"] for r in L if r["cells"] > 0)
        b16 = [r for r in L if r["depth"] == s3][0]["cells"]
        # composition: length-17 stage-1+2 words avoid B16 (stage 3 <= s3 - 1); shorter ones use stage 3 <= s3
        total = max(s12 + (s3 - 1), (s12 - 1) + s3) + 20
        comp_ok = sum(s["classes"] for s in gc["strata"]) == sum(hist) == 6902491710 and s12 == 17 and s3 == 16 and \
            b16 == 119610148 and total == gc["bound"]["total"] == 52
        same_strata = [(x["stratum"], x["classes"], x["stage12_max"]) for x in gc["strata"]] == \
            [(x["stratum"], x["classes"], x["stage12_max"]) for x in gc32["strata"]]
        disch = gc["discharged_conditions"]
        ok = not bad and all(v == "PASS" for v in st.values()) and d12 == "LOCAL_CERTIFIED" and tcb == TCB and \
            gc["label"] == LABEL and comp_ok and same_strata and sorted(gc["external_citation"]) == ["PO-9"] and \
            sorted(disch) == ["PO-13d", "PO-15b", "SwitchShift"] and all(v.startswith("PROVED") for v in disch.values())
        done(step, ok, manifest_mismatches=bad, recorded_status_pass=f"{sum(v == 'PASS' for v in st.values())}/{len(st)}",
             d12=d12, tcb=tcb, label=gc["label"], bound=f"max({s12}+{s3 - 1}, {s12 - 1}+{s3}) + 20 = {total}",
             cited=sorted(gc["external_citation"]), discharged=sorted(disch))
    if step == "paper":
        logs = {}
        for name, args in (("numbers", ["scripts/e033_check_paper_numbers.py", "paper/obtm52_paper.tex",
                                         os.path.join(out, "paper_number_audit.json")]),
                           ("lint", ["scripts/e033_lint_tex.py", "paper/obtm52_paper.tex",
                                     os.path.join(out, "latex_lint.json")])):
            p = subprocess.run([sys.executable, "-I", "-B"] + args, capture_output=True, text=True, cwd=ROOT)
            logs[name] = p.returncode == 0
        a = R(os.path.join(out, "paper_number_audit.json"))
        done(step, all(logs.values()) and a["status"] == "PASS", dv_tags=a.get("dv_tags"),
             mismatches=a.get("mismatches"), lint=logs["lint"])
    if step == "zenodo":
        zs = os.path.join(ROOT, "zenodo_staging")
        z = os.path.join(zs, "files")
        sums = [line.rstrip("\n").split("  ", 1) for line in open(os.path.join(zs, "SHA256SUMS.txt"))
                if line.strip() and not line.startswith("#")]
        present = [(h, p) for h, p in sums if os.path.exists(os.path.join(z, p))]
        bad = [p for h, p in present if sha(os.path.join(z, p)) != h]
        # the per-chunk certificates are additionally pinned by the hash-pinned production ledger
        pins, pin_bad = 0, []
        led = os.path.join(z, "d11/ledger.jsonl")
        if os.path.exists(led):
            for line in open(led):
                e = json.loads(line)
                c = os.path.join(z, "d11", "chunk_%06d" % e["chunk"])
                for f, h in (("audit.cert", e["audit"]["sha256"]), ("res.json.cert", e["sha256"].get("residual_cert"))):
                    if h and os.path.exists(os.path.join(c, f)):
                        pins += 1
                        if sha(os.path.join(c, f)) != h:
                            pin_bad.append(f"{c}/{f}")
        done(step, not bad and not pin_bad, listed=len(sums), staged_present=len(present), mismatched=bad,
             ledger_pins_checked=pins, ledger_pin_mismatches=pin_bad,
             note="files absent from zenodo_staging/files are skipped (stage the archive to check them)")
    raise SystemExit(f"unknown step {step}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "")
