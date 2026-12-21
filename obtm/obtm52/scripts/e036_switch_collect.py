#!/usr/bin/env python3
"""E036 deliverable 5: aggregate the exhaustive independent switch verification into
results/E036/indep_switch_complete.json.

    e036_switch_collect.py <swdir> <stage2_good_exact_dir> <out.json>

<swdir> = artifacts/E036/sw (prep.json, weights.tsv, shards.tsv, out/<shard>.{json,tsv,log}, bench_*.json);
<stage2_good_exact_dir> = artifacts/E036/stage2/good_exact (clean-room Good_t layers, deliverable 2).
Checks, beyond the per-shard checks of build/e032/indep_switch_verify (verdicts, survivor counts, witness replay):
  * every scope mask of scripts/e036_switch_prep.py is verified exactly once over all shards (no gap, no duplicate);
  * a second comparison in Python of every independent verdict and survivor count with the production reference
    (weights.tsv, built from the production TSVs), including the mirror-derived k_eff = 1 verdicts of codes 54 / 56;
  * the number of production SWITCH witness lines of in-scope masks equals the number replayed by the C++ tool;
  * family rebuild: SS6_complete(c), E023 SwitchSafe_6_full(c), E022 SwitchSafe_6(c) (6 codes each), E022
    SwitchSafe_7(0) with the E023 CAP overrides, and the depth-1 families A_sw(d1_z2), A_sw(d1_z6), rebuilt from the
    clean-room Good_<=5 / Good_<=6 layers and the independent verdicts; sets and file SHA-256 must equal the
    production files.
Masks with a production UNSAFE verdict belong to no family; they are not re-run, which can only shrink the rebuilt
families (conservative).  Exit 0 iff PASS."""
import glob
import hashlib
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import e023_depth1 as D1  # noqa: E402  (signature parsing and pull-back of the depth-1 families)

CODES = (0, 18, 28, 46, 54, 56)
FULL = 0xFFFFFF
OK_V = ("SAFE", "SWITCH_SAFE")


def A(p):
    return os.path.join(ROOT, p)


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha(p):
    with open(p, "rb") as f:
        return sha_bytes(f.read())


def canon(h):
    return h ^ FULL if h >> 23 & 1 else h


def fam(p):
    return {canon(int(s, 16)) for s in open(p) if s.strip() and s[0] != "#"}


def render_like(path, masks):
    """the production file format: its own header line, then "%06x" per mask, sorted"""
    head = open(path).readline()
    return (head + "".join("%06x\n" % m for m in sorted(masks))).encode()


def tsv(p):
    with open(p) as f:
        hd = f.readline().rstrip("\n").split("\t")
        for line in f:
            yield dict(zip(hd, line.rstrip("\n").split("\t")))


def ledger_rows():
    out = {}
    for r in tsv(A("results/E036/cpu_ledger.tsv")):
        if r["stage"] == "E036-D" and r["label"].startswith("sw_"):
            out[r["label"]] = r
    return out


def cpu_of(r):
    return max(float(r["user_s"]) + float(r["sys_s"]), float(r.get("live_cpu_s") or 0))


# The frozen two-machine split of the 17 shards (by est_cpu_s, 37% / 63%); the regexes are disjoint and cover all.
MINI_REGEX = r"^(s6_c28_01|s6_c54_01|s7_c0_00|s7_c0_01|s7_c0_02|s7_c0_03)$"


def machines(per):
    out = {}
    for m in ("mac_mini_8_threads", "macbook_pro_10_threads"):
        sel = [x for x in per if bool(re.match(MINI_REGEX, x["name"])) == (m.startswith("mac_mini"))]
        out[m] = {"shards": [x["name"] for x in sel], "masks": sum(x["masks"] for x in sel),
                  "cpu_s": round(sum(x["cpu_s"] or 0 for x in sel), 1),
                  "shard_wall_s_sum": round(sum(x["wall_s"] for x in sel), 1),
                  "threads": sorted({x["threads"] for x in sel})}
    return out


def main(swdir, s2dir, out):
    ok = True
    prep = json.load(open(os.path.join(swdir, "prep.json")))
    ok &= prep["status"] == "PASS"
    shards = list(tsv(os.path.join(swdir, "shards.tsv")))
    led = ledger_rows()
    # ---- per-shard records
    per, tot = [], dict(errors=0, verdict_mismatches=0, survivor_count_mismatches=0, masks_without_reference=0,
                        switch_witnesses_checked=0, switch_witnesses_reproduced=0, undischarged_witnesses_checked=0,
                        undischarged_witnesses_reproduced=0, survivors_examined=0, f1_entries_scanned=0,
                        shards=len(shards), shards_pass=0, cpu_s=0.0, guard_cpu_s=0.0, wall_s=0.0, build_s=0.0,
                        max_rss_gib=0.0, masks=0, capped_reference_lines_skipped=0)
    indep = {}
    dup = 0
    for sh in shards:
        n = sh["name"]
        jp = os.path.join(swdir, "out", n + ".json")
        if not os.path.exists(jp) or not os.path.exists(os.path.join(swdir, "out", ".done_" + n)):
            per.append({"name": n, "status": "MISSING"})
            ok = False
            continue
        d = json.load(open(jp))
        r, w, e = d["reference"], d["witness_replay"], d["errors"]
        lr, lg = led.get("sw_" + n), led.get("sw_" + n + "#guard")
        cpu = cpu_of(lr) if lr else None
        good = (d["status"] == "PASS" and d["no_errors"] and d["masks"] == int(sh["masks"]) and r["verdict_mismatches"] == 0
                and r["survivor_count_mismatches_safe_switch"] == 0 and r["masks_without_reference"] == 0
                and w["switch_checked"] == w["switch_reproduced"] and w["undischarged_checked"] == w["undischarged_reproduced"]
                and d["verdicts"]["UNSAFE_UNDISCHARGED"] == 0 and lr is not None and int(lr["exit"]) == 0)
        tot["shards_pass"] += good
        ok &= good
        tot["masks"] += d["masks"]
        tot["errors"] += sum(e.values())
        tot["verdict_mismatches"] += r["verdict_mismatches"]
        tot["survivor_count_mismatches"] += r["survivor_count_mismatches_safe_switch"]
        tot["masks_without_reference"] += r["masks_without_reference"]
        tot["capped_reference_lines_skipped"] += r["capped_reference_lines_skipped"]
        tot["switch_witnesses_checked"] += w["switch_checked"]
        tot["switch_witnesses_reproduced"] += w["switch_reproduced"]
        tot["undischarged_witnesses_checked"] += w["undischarged_checked"]
        tot["undischarged_witnesses_reproduced"] += w["undischarged_reproduced"]
        tot["survivors_examined"] += d["survivors_examined"]
        tot["f1_entries_scanned"] += d["f1_entries_scanned"]
        tot["wall_s"] += d["wall_s"]
        tot["build_s"] += d["build_s"]
        if lr:
            tot["cpu_s"] += cpu
            tot["max_rss_gib"] = max(tot["max_rss_gib"], int(float(lr["maxrss_bytes"])) / 2**30)
        if lg:
            tot["guard_cpu_s"] += cpu_of(lg)
        per.append({"name": n, "layer": int(sh["layer"]), "code": int(sh["code"]), "masks": d["masks"],
                    "verdicts": d["verdicts"], "verdict_mismatches": r["verdict_mismatches"],
                    "survivor_count_mismatches": r["survivor_count_mismatches_safe_switch"],
                    "switch_witnesses": [w["switch_checked"], w["switch_reproduced"]],
                    "survivors_examined": d["survivors_examined"], "threads": d["threads"], "build_s": d["build_s"],
                    "wall_s": d["wall_s"], "cpu_s": None if cpu is None else round(cpu, 1),
                    "max_rss_gib": None if lr is None else round(int(float(lr["maxrss_bytes"])) / 2**30, 2),
                    "b16_raw_1909413996": d.get("b16_raw_1909413996"), "status": "PASS" if good else "FAIL"})
        for row in tsv(os.path.join(swdir, "out", n + ".tsv")):
            k = (int(row["code"]), int(row["mask"]))
            dup += k in indep
            indep[k] = (row["verdict"], int(row["survivors"]), int(sh["layer"]))
    # ---- coverage: every scope mask exactly once
    scope = {}
    for c in CODES:
        for line in open(os.path.join(swdir, "s6_code%d.txt" % c)):
            cc, m = map(int, line.split())
            scope[(cc, m)] = 6
    for line in open(os.path.join(swdir, "s7_code0.txt")):
        cc, m = map(int, line.split())
        scope[(cc, m)] = 7
    cov = {"scope_masks": len(scope), "verified": len(indep), "duplicates": dup,
           "missing": len(set(scope) - set(indep)), "outside_scope": len(set(indep) - set(scope))}
    ok &= dup == 0 and cov["missing"] == 0 and cov["outside_scope"] == 0
    # ---- second comparison (Python) against the production reference
    py_vm = py_sm = py_n = 0
    mirror = {"54": [0, 0, 0], "56": [0, 0, 0]}
    for r in tsv(os.path.join(swdir, "weights.tsv")):
        k = (int(r["code"]), int(r["mask"]))
        if k not in indep:
            continue
        v, s, _L = indep[k]
        py_n += 1
        bad_v = v != r["ref_verdict"]
        bad_s = not bad_v and s != int(r["ref_survivors"])
        py_vm += bad_v
        py_sm += bad_s
        if "derived_code" in r["source"]:
            x = mirror[str(k[0])]
            x[0] += 1
            x[1] += bad_v
            x[2] += bad_s
    pycmp = {"compared": py_n, "verdict_mismatches": py_vm, "survivor_count_mismatches": py_sm}
    ok &= py_n == len(scope) and py_vm == 0 and py_sm == 0
    mirror = {c: {"compared": x[0], "verdict_mismatches": x[1], "survivor_count_mismatches": x[2]} for c, x in mirror.items()}
    ok &= all(v["compared"] > 0 and v["verdict_mismatches"] == v["survivor_count_mismatches"] == 0 for v in mirror.values())
    # ---- expected witness lines (production SWITCH witnesses of in-scope masks)
    wit_files = set()
    for p in glob.glob(os.path.join(swdir, "wit_s*_code*.txt")):
        wit_files |= set(open(p).read().strip().split(","))
    exp_w, sw_with_w = 0, set()
    for p in sorted(wit_files):
        with open(A(p)) as f:
            next(f)
            for line in f:
                t = line.split("\t", 3)
                k = (int(t[0]), int(t[1]))
                if t[2] == "SWITCH" and k in scope:
                    exp_w += 1
                    sw_with_w.add(k)
    n_sw = sum(1 for v in indep.values() if v[0] == "SWITCH_SAFE")
    wit = {"production_switch_witness_lines_in_scope": exp_w, "replayed": tot["switch_witnesses_reproduced"],
           "switch_safe_masks": n_sw, "switch_safe_masks_with_recorded_witness": len(sw_with_w),
           "note": "every recorded production SWITCH witness of an in-scope mask is replayed; the mirror-derived "
                   "k_eff = 1 verdicts of codes 54 / 56 carry no witness file, their SWITCH_SAFE verdicts are "
                   "re-derived directly by the independent tool (every survivor rescued)"}
    ok &= exp_w == tot["switch_witnesses_checked"] == tot["switch_witnesses_reproduced"]
    # ---- family rebuild
    def layer(t, c):
        return {canon(int(s, 16)) for s in open(os.path.join(s2dir, "layer%d" % t, "good_exact_code%d.txt" % c))
                if s.strip() and s[0] != "#"}
    gle = {c: [set() for _ in range(8)] for c in CODES}
    for c in CODES:
        acc = set()
        for t in range(8):
            acc |= layer(t, c)
            gle[c][t] = set(acc)
    okm = lambda c, L: {m for (cc, m), v in indep.items() if cc == c and v[2] == L and v[0] in OK_V}  # noqa: E731
    fr = {}

    def cmp(name, path, rebuilt):
        ref = fam(path)
        b = render_like(path, rebuilt)
        fr[name] = {"file": os.path.relpath(path, ROOT), "masks": len(rebuilt), "set_equal": rebuilt == ref,
                    "sha256_production": sha(path), "sha256_rebuilt": sha_bytes(b)}
        fr[name]["equal"] = fr[name]["set_equal"] and fr[name]["sha256_production"] == fr[name]["sha256_rebuilt"]
        return rebuilt

    e022_v = {c: {} for c in CODES}
    for c in CODES:
        for r in tsv(A("artifacts/E022/switchsafe6/out/c%d.tsv" % c)):
            e022_v[c][int(r["mask"])] = r["verdict"]
    cap6 = {c: set() for c in CODES}
    for b in range(4):
        for r in tsv(A("artifacts/E023/c/cap6_b%d.tsv" % b)):
            if r["verdict"] == "SWITCH_SAFE":
                cap6[int(r["code"])].add(int(r["mask"]))
    sw6_rebuilt = {}
    for c in CODES:
        ok6 = okm(c, 6)
        g5 = gle[c][5]
        sel22 = {m for m, v in e022_v[c].items() if v in OK_V}
        sw6_rebuilt[c] = cmp("E022_SwitchSafe_6_code%d" % c, A("artifacts/E022/switchsafe6/d6/good_masks_code%d.txt" % c),
                             g5 | (sel22 & ok6))
        cmp("E023_SwitchSafe_6_full_code%d" % c, A("artifacts/E023/switchsafe6full/d6/good_masks_code%d.txt" % c),
            g5 | ((sel22 | cap6[c]) & ok6))
        cmp("E027_SS6_complete_code%d" % c, A("artifacts/E027/ss6_complete/d6/good_masks_code%d.txt" % c), g5 | ok6)
    d7 = A("artifacts/E022/switchsafe7/d7_switch_c0")
    v7 = {int(r["mask"]): r["verdict"] for r in tsv(os.path.join(d7, "verdicts.tsv"))}
    ok7 = okm(0, 7)
    sw7_e022 = cmp("E022_SwitchSafe_7_code0", os.path.join(d7, "good_masks_code0.txt"),
                   gle[0][6] | ({m for m, v in v7.items() if v in OK_V} & ok7))
    over = set()
    for b in range(4):
        for r in tsv(A("artifacts/E023/stream/cap7_c0_b%d.tsv" % b)):
            if r["verdict"] == "SWITCH_SAFE":
                over.add(int(r["mask"]))
    sw7_stream = sw7_e022 | (over & ok7)
    fr["SwitchSafe_7_code0_with_E023_overrides"] = {"masks": len(sw7_stream), "override_masks_confirmed": len(over & ok7),
                                                    "override_masks": len(over), "equal": over <= ok7}
    # depth-1 families: A_sw = SafeU1 u pull_{L=1}(SwitchSafe_7) u pull_{L=2}(SwitchSafe_6)
    for tag, fpath, sw7c0 in (("d1_z2", "artifacts/E023/pivot/fam_stream/d1_z2_Asw/good_masks_code0.txt", sw7_stream),
                              ("d1_z6", "artifacts/E023/pivot/fam/d1_z6_Asw/good_masks_code0.txt", sw7_e022)):
        sg = D1.sigs(tag)
        sw7 = {c: (sw7c0 if c == 0 else gle[c][6]) for c in CODES}
        base = fam(A("artifacts/E021/safe_u1/%s/good_masks_code0.txt" % tag))
        Asw = base | D1.pull(sg, {1: sw7}, (1,)) | D1.pull(sg, {2: sw6_rebuilt}, (2,))
        cmp("A_sw_%s" % tag, A(fpath), Asw)
    ok &= all(v["equal"] for v in fr.values())
    # ---- per layer / code summary
    layers = {}
    for L, key in ((6, "sw6"), (7, "sw7")):
        vs = [v for v in indep.values() if v[2] == L]
        layers[key] = {"masks": len(vs), "verdicts": {x: sum(1 for v in vs if v[0] == x) for x in
                                                      ("SAFE", "SWITCH_SAFE", "UNSAFE_UNDISCHARGED")},
                       "per_code": {str(c): {"masks": sum(1 for (cc, _m), v in indep.items() if cc == c and v[2] == L),
                                             "SAFE": sum(1 for (cc, _m), v in indep.items() if cc == c and v[2] == L and v[0] == "SAFE"),
                                             "SWITCH_SAFE": sum(1 for (cc, _m), v in indep.items() if cc == c and v[2] == L and v[0] == "SWITCH_SAFE")}
                                    for c in CODES if any(cc == c and v[2] == L for (cc, _m), v in indep.items())}}
    tot["masks_in_scope"] = len(scope)
    tot["undischarged_in_scope"] = sum(1 for v in indep.values() if v[0] == "UNSAFE_UNDISCHARGED")
    ok &= tot["undischarged_in_scope"] == 0 and tot["masks"] == len(scope) and tot["errors"] == 0
    tot["cpu_h"] = round(tot["cpu_s"] / 3600, 2)
    tot["cpu_s"] = round(tot["cpu_s"], 1)
    tot["wall_h"] = round(tot["wall_s"] / 3600, 2)
    tot["max_rss_gib"] = round(tot["max_rss_gib"], 2)
    # elapsed time of the driver (first start to last done) from its log
    ts = [l[1:20] for l in open(A("artifacts/E036/logs/switch_run.log")) if re.match(r"\[\d{4}-\d\d-\d\d", l)]
    bench = {}
    for p in sorted(glob.glob(os.path.join(swdir, "bench_*.json"))):
        b = json.load(open(p))
        bench[os.path.basename(p)] = {k: b.get(k) for k in ("masks", "threads", "build_s", "scan_wall_s", "wall_s",
                                                             "survivors_examined", "f1_entries_scanned", "status")}
    if os.path.exists(os.path.join(swdir, "bench_projection.json")):
        bench["projection"] = json.load(open(os.path.join(swdir, "bench_projection.json")))
    res = {"experiment": "E036-5 exhaustive independent switch verification (O6): SS6* admitted layer 6 (6 codes) and the "
                         "SwitchSafe_7 / SwitchSafe_6 masks of the depth-1 closures",
           "tool": "build/e032/indep_switch_verify (src/e032/indep_switch_verify.cpp; zero shared code with "
                   "src/e023/switch_stream.cpp); B16 from the independent stage-3 search (artifacts/E036/b16/"
                   "indep_b16_cells.u64, SHA-256 pinned bd02062c...)",
           "scope": {"prep": "artifacts/E036/sw/prep.json", "landing_codes": prep["landing_codes"],
                     "L1_codes_with_switch_masks": prep["L1_codes_with_switch_masks"],
                     "lists": {**{"s6_code%s" % c: prep["codes"][c]["s6"]["list"]["sha256"] for c in prep["codes"]},
                               "s7_code0": prep["codes"]["0"]["s7"]["list"]["sha256"]},
                     "per_code": {c: {k: v for k, v in prep["codes"][c]["s6"].items() if k not in ("list",)}
                                  for c in prep["codes"]},
                     "s7": {k: v for k, v in prep["codes"]["0"]["s7"].items() if k != "list"}},
           "unsafe_exclusion": prep["unsafe_exclusion"],
           "coverage": cov, "python_second_comparison": pycmp, "mirror_derived_keff1_54_56": mirror,
           "witnesses": wit, "family_rebuild": fr, "layers": layers, "totals": tot, "shards": per,
           "machines": machines(per),
           "driver_elapsed_this_host": {"first": ts[0] if ts else None, "last": ts[-1] if ts else None,
                                        "note": "from this host's artifacts/E036/logs/switch_run.log (Mac mini share "
                                                "only); the MacBook Pro share ran from its own driver"},
           "benchmark": bench,
           "o6_upgrade": "LOCAL_CERTIFIED -> INDEPENDENTLY_REPRODUCED",
           "status": "PASS" if ok else "FAIL"}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({"status": res["status"], "masks": tot["masks"], "cov": cov, "py": pycmp,
                      "fam_equal": sum(v["equal"] for v in fr.values()), "fams": len(fr), "cpu_h": tot["cpu_h"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
