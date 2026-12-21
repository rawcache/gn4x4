#!/usr/bin/env python3
"""E036 deliverable 3: collect the hardened E035 binaries' full-data runs into results/E036/hardened_closeout.json.

    e036_closeout_collect.py <closeout_dir> <out.json>

Reads the raw tool outputs written by scripts/e036_heavy.sh closeout (artifacts/E036/closeout):
  po13c_nosigtab.json   build/e032/po13c_nosigtab (E035 hardened build), depths 1..10, 4 threads
  d12_census.json       build/e029/d12_cert_verify census (E035 fix: nonzero exit on missing / extra / duplicate rows)
  d12_check.json        build/e029/d12_cert_verify check: full replay of every certificate
  bset_indep_enum.json  build/e030/bset_indep_enum run on SS6_complete(18); b18_p0.u64 / b18_p1.u64
and the exit codes, CPU and RSS of each job from results/E036/cpu_ledger.tsv (stage E036-B).  Every count is compared
with its published value (paper Tables 3 and 14, results/E029, results/E030, results/E032); the B(18,s) files are
compared byte for byte with artifacts/E030 and by SHA-256 with results/E030/b18_exact.json (Table 14).
Standard library only."""
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HIST = [4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717, 1242871835, 4670577531, 860329718, 17470]
P1_SHA_TABLE14 = "acb2af07c64944760905455aeaf38bd74d0e95aa157c76f9f666a4ddb9618a72"


def A(p):
    return os.path.join(ROOT, p)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def same_bytes(a, b):
    if os.path.getsize(a) != os.path.getsize(b):
        return False
    with open(a, "rb") as f, open(b, "rb") as g:
        while True:
            x, y = f.read(1 << 22), g.read(1 << 22)
            if x != y:
                return False
            if not x:
                return True


def ledger():
    out = {}
    with open(A("results/E036/cpu_ledger.tsv")) as f:
        hd = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(hd, line.rstrip("\n").split("\t")))
            if r["stage"] == "E036-B" and not r["label"].endswith("#guard"):
                out[r["label"]] = r   # the last row of a label wins (a re-run replaces an earlier one)
    return out


def job(L, label):
    r = L.get(label)
    if r is None:
        return {"exit_code": None}
    return {"exit_code": int(r["exit"]), "cpu_s": round(max(float(r["user_s"]) + float(r["sys_s"]),
                                                            float(r["live_cpu_s"] or 0)), 1),
            "wall_s": float(r["wall_s"]), "max_rss_gib": round(int(float(r["maxrss_bytes"])) / 2**30, 2),
            "guard_status": r["status"]}


def main(d, out):
    L = ledger()
    J = lambda n: json.load(open(os.path.join(d, n)))  # noqa: E731
    steps = {}
    p = J("po13c_nosigtab.json")
    s = dict(tool="build/e032/po13c_nosigtab (E035 hardened build)", **job(L, "po13c_full"),
             classes_depth1_to_10=p["classes_depth1_to_dmax"], dmax=p["dmax"],
             missing_descent_total=p["missing_descent_total"], lipschitz_violations=p["lipschitz_violations"],
             depth_counts_equal_published=p["depth_counts"] == HIST, sigtab_opened=p["sigtab_opened"],
             spot_checks=f'{p["spot_check_passed"]}/{p["spot_check_total"]}', tool_status=p["status"],
             output_sha256=sha(os.path.join(d, "po13c_nosigtab.json")))
    rec = json.load(open(A("results/E032/po13c_nosigtab.json")))
    s["equal_to_E032_record"] = (p["depth_counts"] == rec["depth_counts"] and p["missing_descent_total"] ==
                                 rec["missing_descent_total"] and p["classes_depth1_to_dmax"] == rec["classes_depth1_to_10"])
    s["status"] = "PASS" if (s["exit_code"] == 0 and p["status"] == "PASS" and p["classes_depth1_to_dmax"] == 6042144518
                             and p["missing_descent_total"] == 0 and p["lipschitz_violations"] == 0
                             and s["depth_counts_equal_published"] and s["equal_to_E032_record"]
                             and p["sigtab_opened"] is False) else "FAIL"
    steps["po13c"] = s
    c = J("d12_census.json")
    s = dict(tool="build/e029/d12_cert_verify census (E035 hardened build)", **job(L, "d12_census"),
             depth12_classes=c["depth12_classes"], certificate_rows=c["certificate_rows"],
             distinct_ids=c["distinct_ids"], missing=c["missing"], extra=c["extra"], duplicates=c["duplicates"],
             tool_status=c["status"], certificate_files=24)
    s["status"] = "PASS" if (s["exit_code"] == 0 and c["status"] == "PASS" and c["depth12_classes"] == 17470
                             and c["certificate_rows"] == 17470 and c["missing"] == c["extra"] == c["duplicates"] == 0) \
        else "FAIL"
    steps["d12_census"] = s
    k = J("d12_check.json")
    cnt = k["counts"]
    s = dict(tool="build/e029/d12_cert_verify check (E035 hardened build)", **job(L, "d12_check"),
             counts=cnt, certified=k["certified"], certificate_rows=k["certificate_rows"],
             rejected=k["certificate_rows"] - sum(v for x, v in cnt.items() if x.startswith("CERTIFIED")),
             masks_tested=k["masks_tested"], tool_status=k["status"])
    s["status"] = "PASS" if (s["exit_code"] == 0 and k["status"] == "PASS" and s["certified"] == 17470
                             and s["certificate_rows"] == 17470 and s["rejected"] == 0
                             and all(x.startswith("CERTIFIED") for x in cnt)) else "FAIL"
    steps["d12_check"] = s
    b = J("bset_indep_enum.json")
    e30 = json.load(open(A("results/E030/b18_exact.json")))["equality_p0"]
    f0, f1 = os.path.join(d, "b18_p0.u64"), os.path.join(d, "b18_p1.u64")
    h0, h1 = sha(f0), sha(f1)
    s = dict(tool="build/e030/bset_indep_enum run (SS6_complete(18))", **job(L, "b18_indep_enum"),
             pairings=b["pairings"], tool_status=b["status"], p0_sha256=h0, p1_sha256=h1,
             p1_sha256_equal_table14=h1 == P1_SHA_TABLE14 == e30["file_sha256_p1"],
             p0_sha256_equal_E030=h0 == e30["file_sha256_p0"],
             byte_identical_E030=same_bytes(f0, A("artifacts/E030/b18_p0.u64")) and same_bytes(f1, A("artifacts/E030/b18_p1.u64")))
    s["status"] = "PASS" if (s["exit_code"] == 0 and b["status"] == "DONE" and b["pairings"] == [995192, 1004838]
                             and s["p1_sha256_equal_table14"] and s["p0_sha256_equal_E030"] and s["byte_identical_E030"]) \
        else "FAIL"
    steps["b18"] = s
    res = {"experiment": "E036-3 hardened E035 binaries on full data (po13c depths 1..10, d12 census + check, B(18,s))",
           "inputs": {"nib": "artifacts/E015/obtm_r54_depth.nib", "targets": "artifacts/E028/obtm_clean_targets.bin",
                      "d12_certificates": "artifacts/E029/c2/{pilot,s00a,s01..s22}.json.cert",
                      "family": "artifacts/E027/ss6_complete/d6/good_masks_code18.txt"},
           "steps": steps, "cpu_s": round(sum(v.get("cpu_s", 0) for v in steps.values()), 1),
           "status": "PASS" if all(v["status"] == "PASS" for v in steps.values()) else "FAIL"}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({k: v["status"] for k, v in steps.items()} | {"status": res["status"]}))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
