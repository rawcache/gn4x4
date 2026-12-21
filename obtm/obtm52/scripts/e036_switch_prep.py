#!/usr/bin/env python3
"""E036 deliverable 5 prep: exact scope of the exhaustive independent switch verification (O6).

    e036_switch_prep.py <outdir> <out.json>

Scope (all masks whose SAFE / SWITCH_SAFE verdict is load-bearing in the OBTM <= 52 proof):
  S6   every admitted layer-6 mask of SS6* = SwitchSafe_6_complete (artifacts/E027/ss6_complete/d6), all 6 codes:
       ss6_complete(c) \\ Good_<=5(c); this contains every layer-6 mask of E022 SwitchSafe_6 (checked here), the
       L = 2 pull-back source of the depth-1 families d1_z2 and d1_z6.
  S7   every layer-7 mask of SwitchSafe_7 actually used by the depth-1 families: the L = 1 landing codes of d1_z2 and
       d1_z6 are read from artifacts/E021/dw/sigs_<tag>.txt; a landing code has switch masks only if it carries
       E022 layer-7 verdicts (code 0); codes 28 / 54 use Good_<=6 only (scripts/e023_depth1.py).  The used set is the
       E022 d7_switch_c0 family minus Good_<=6, plus the 28,408 E023 CAP-override SWITCH_SAFE masks.
The other seven depth-1 classes close with E021 SafeU1 / U7S6 families, which contain no switch verdicts.
UNSAFE_UNDISCHARGED (and UNSAFE_CAP) masks are not run: they are outside every admitted family, so excluding them can
only make the families smaller, never admit a mask; the exclusion is conservative.

Writes <outdir>/s6_code<c>.txt, <outdir>/s7_code0.txt ("code mask" decimal lines, the indep_switch_verify mask_list
format), <outdir>/refs_s6_code<c>.txt, <outdir>/wit_s6_code<c>.txt, refs_s7_code0.txt, wit_s7_code0.txt
(comma lists), <outdir>/weights.tsv (code mask layer ref_verdict ref_survivors ref_scanned keff1 source) and <out.json>.
"""
import glob
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODES = (0, 18, 28, 46, 54, 56)
FULL = 0xFFFFFF
D1_SWITCH_TAGS = ("d1_z2", "d1_z6")
SW7_CODES = (0,)   # codes with E022 layer-7 verdicts that occur as L = 1 landing codes of the switch classes


def A(p):
    return os.path.join(ROOT, p)


def R(p):
    return os.path.relpath(p, ROOT)


def canon(h):
    if bin(h).count("1") != 12 or h > FULL:
        raise ValueError("bad mask %06x" % h)
    return h ^ FULL if h >> 23 & 1 else h


def fam(p):
    out = set()
    with open(p) as f:
        for s in f:
            s = s.strip()
            if s and s[0] != "#":
                out.add(canon(int(s, 16)))
    return out


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def good(d, c):
    return fam(A("artifacts/E020/good36/d%d/good_masks_code%d.txt" % (d, c)))


def tsv_rows(p):
    with open(p) as f:
        hd = f.readline().rstrip("\n").split("\t")
        for line in f:
            yield dict(zip(hd, line.rstrip("\n").split("\t")))


def main(outdir, out):
    os.makedirs(outdir, exist_ok=True)
    rep = {"experiment": "E036-D switch verification scope", "codes": {}, "checks": {}}
    ok = True
    g5 = {c: good(5, c) for c in CODES}
    g6 = {c: good(6, c) for c in CODES}
    g7 = {0: good(7, 0)}
    # ---- landing codes of the switch classes
    land = {}
    for tag in D1_SWITCH_TAGS:
        L = {1: set(), 2: set(), 3: set()}
        with open(A("artifacts/E021/dw/sigs_%s.txt" % tag)) as f:
            for s in f:
                if s.startswith("S "):
                    t = s.split()
                    L[int(t[2])].add(int(t[3]))
        land[tag] = {str(k): sorted(v) for k, v in L.items()}
    rep["landing_codes"] = land
    l1 = set().union(*(set(land[t]["1"]) for t in D1_SWITCH_TAGS))
    has7 = {c for c in CODES if os.path.isfile(A("artifacts/E022/switchsafe7/d7_switch_c%d/verdicts.tsv" % c))}
    rep["layer7_verdict_codes_E022"] = sorted(has7)
    rep["L1_codes_with_switch_masks"] = sorted(l1 & has7)
    ok &= sorted(l1 & has7) == list(SW7_CODES)
    # ---- reference verdicts (E022 out, E023 cap6, E027 k_eff = 1 streams, E027 mirror-derived 54/56)
    ref6, srcmap = {}, {}
    conflicts = 0

    def add_ref(p, store):
        nonlocal conflicts
        for r in tsv_rows(p):
            k = (int(r["code"]), int(r["mask"]))
            v = r["verdict"]
            if v == "UNSAFE_CAP":
                continue
            if k in store and store[k][0] != v:
                conflicts += 1
            store[k] = (v, int(r["survivors"]), int(r["scanned"]), int(r["k_eff"]), R(p))

    files6 = {c: [] for c in CODES}
    wits6 = {c: [] for c in CODES}
    for c in CODES:
        files6[c].append(A("artifacts/E022/switchsafe6/out/c%d.tsv" % c))
        wits6[c].append(A("artifacts/E022/switchsafe6/out/c%d.w.tsv" % c))
        for b in range(4):
            files6[c].append(A("artifacts/E023/c/cap6_b%d.tsv" % b))
            wits6[c].append(A("artifacts/E023/c/cap6_b%d.w.tsv" % b))
        for p in sorted(glob.glob(A("artifacts/E027/b/out/b2[st]_c%d_[0-9][0-9].tsv" % c))
                        + glob.glob(A("artifacts/E027/b/out/batch_c%d_[0-9][0-9].tsv" % c))):
            files6[c].append(p)
            wits6[c].append(p[:-4] + ".w.tsv")
        dp = A("artifacts/E027/b/mirror/derived_code%d.tsv" % c)
        if os.path.isfile(dp):
            files6[c].append(dp)
    seen_files = set()
    for c in CODES:
        for p in files6[c]:
            if p not in seen_files:
                seen_files.add(p)
                add_ref(p, ref6)
        for p in wits6[c]:
            if not os.path.isfile(p):
                raise SystemExit("missing witness file " + p)
    rep["checks"]["reference_conflicts_s6"] = conflicts
    ok &= conflicts == 0
    # ---- S6
    tot6 = 0
    wrows = []
    for c in CODES:
        ss6c = fam(A("artifacts/E027/ss6_complete/d6/good_masks_code%d.txt" % c))
        adm = ss6c - g5[c]
        sw6 = fam(A("artifacts/E022/switchsafe6/d6/good_masks_code%d.txt" % c))
        full = fam(A("artifacts/E023/switchsafe6full/d6/good_masks_code%d.txt" % c))
        keff1 = set()
        for line in open(A("artifacts/E027/b/lists/keff1_code%d.txt" % c)):
            v = line.split()
            if len(v) == 2 and v[0] == str(c):
                keff1.add(int(v[1]))
        cr = {"ss6_complete": len(ss6c), "good_le5": len(g5[c]), "g5_subset_ss6_complete": g5[c] <= ss6c,
              "admitted_layer6": len(adm), "admitted_in_layer6": adm <= g6[c] - g5[c],
              "layer6": len(g6[c] - g5[c]),
              "e022_switchsafe6_layer6": len(sw6 - g5[c]), "e022_switchsafe6_layer6_in_admitted": (sw6 - g5[c]) <= adm,
              "e023_ss6_full_layer6": len(full - g5[c]), "e023_ss6_full_layer6_in_admitted": (full - g5[c]) <= adm,
              "admitted_keff1": len(adm & keff1), "admitted_keff_ge2": len(adm - keff1)}
        miss, vc = 0, {}
        lines = []
        for m in sorted(adm):
            r = ref6.get((c, m))
            if r is None:
                miss += 1
                continue
            vc[r[0]] = vc.get(r[0], 0) + 1
            lines.append("%d %d\n" % (c, m))
            wrows.append("%d\t%d\t6\t%s\t%d\t%d\t%d\t%s\n" % (c, m, r[0], r[1], r[2], int(m in keff1), r[4]))
        cr["reference_verdicts"] = vc
        cr["admitted_without_reference"] = miss
        ok &= (miss == 0 and set(vc) <= {"SAFE", "SWITCH_SAFE"} and cr["g5_subset_ss6_complete"] and cr["admitted_in_layer6"]
               and cr["e022_switchsafe6_layer6_in_admitted"] and cr["e023_ss6_full_layer6_in_admitted"])
        lp = os.path.join(outdir, "s6_code%d.txt" % c)
        open(lp, "w").writelines(lines)
        open(os.path.join(outdir, "refs_s6_code%d.txt" % c), "w").write(",".join(R(p) for p in files6[c]) + "\n")
        open(os.path.join(outdir, "wit_s6_code%d.txt" % c), "w").write(",".join(R(p) for p in wits6[c]) + "\n")
        cr["list"] = {"path": R(lp), "masks": len(lines), "sha256": sha(lp)}
        cr["ss6_complete_sha256"] = sha(A("artifacts/E027/ss6_complete/d6/good_masks_code%d.txt" % c))
        cr["e022_switchsafe6_sha256"] = sha(A("artifacts/E022/switchsafe6/d6/good_masks_code%d.txt" % c))
        tot6 += len(lines)
        rep["codes"][str(c)] = {"s6": cr}
    # ---- S7 (code 0)
    d7 = A("artifacts/E022/switchsafe7/d7_switch_c0")
    sw7 = fam(os.path.join(d7, "good_masks_code0.txt"))
    ref7 = {}
    add_ref(os.path.join(d7, "verdicts.tsv"), ref7)
    ov = {}
    files7 = [os.path.join(d7, "verdicts.tsv")]
    wits7 = [os.path.join(d7, "witness.tsv")]
    for b in range(4):
        p = A("artifacts/E023/stream/cap7_c0_b%d.tsv" % b)
        files7.append(p)
        wits7.append(p[:-4] + ".w.tsv")
        for r in tsv_rows(p):
            ov[(int(r["code"]), int(r["mask"]))] = r["verdict"]
        add_ref(p, ref7)
    ovsw = {m for (c, m), v in ov.items() if v == "SWITCH_SAFE"}
    used7 = (sw7 - g6[0]) | ovsw
    vc7, miss7, lines7 = {}, 0, []
    for m in sorted(used7):
        r = ref7.get((0, m))
        if r is None:
            miss7 += 1
            continue
        vc7[r[0]] = vc7.get(r[0], 0) + 1
        lines7.append("0 %d\n" % m)
        wrows.append("0\t%d\t7\t%s\t%d\t%d\t%d\t%s\n" % (m, r[0], r[1], r[2], int(r[3] == 1), r[4]))
    lp = os.path.join(outdir, "s7_code0.txt")
    open(lp, "w").writelines(lines7)
    open(os.path.join(outdir, "refs_s7_code0.txt"), "w").write(",".join(R(p) for p in files7) + "\n")
    open(os.path.join(outdir, "wit_s7_code0.txt"), "w").write(",".join(R(p) for p in wits7) + "\n")
    s7 = {"e022_switchsafe7_family": len(sw7), "good_le6": len(g6[0]), "g6_subset": g6[0] <= sw7,
          "e022_layer7": len(sw7 - g6[0]), "e023_override_switch_safe": len(ovsw),
          "override_verdicts": {v: sum(1 for x in ov.values() if x == v) for v in sorted(set(ov.values()))},
          "override_disjoint_from_e022": not (ovsw & sw7), "used_layer7": len(used7),
          "used_in_layer7": used7 <= g7[0] - g6[0], "reference_verdicts": vc7, "without_reference": miss7,
          "list": {"path": R(lp), "masks": len(lines7), "sha256": sha(lp)},
          "e022_switchsafe7_sha256": sha(os.path.join(d7, "good_masks_code0.txt"))}
    ok &= (s7["g6_subset"] and s7["override_disjoint_from_e022"] and s7["used_in_layer7"] and miss7 == 0
           and set(vc7) <= {"SAFE", "SWITCH_SAFE"} and len(ovsw) == 28408)
    rep["codes"]["0"]["s7"] = s7
    with open(os.path.join(outdir, "weights.tsv"), "w") as f:
        f.write("code\tmask\tlayer\tref_verdict\tref_survivors\tref_scanned\tkeff1\tsource\n")
        f.writelines(wrows)
    rep["totals"] = {"s6_masks": tot6, "s7_masks": len(lines7), "all": tot6 + len(lines7)}
    rep["unsafe_exclusion"] = ("UNSAFE_UNDISCHARGED / UNSAFE_CAP masks are not admitted to any family; leaving them out "
                               "of the run can only shrink the verified families, so it is conservative")
    rep["status"] = "PASS" if ok else "FAIL"
    json.dump(rep, open(out, "w"), indent=1)
    print(json.dumps({"totals": rep["totals"], "status": rep["status"],
                      "s6": {c: rep["codes"][c]["s6"]["list"]["masks"] for c in rep["codes"]}, "s7": s7["used_layer7"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
