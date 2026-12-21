#!/usr/bin/env python3
"""E036 deliverable 5: cut the scope lists of e036_switch_prep.py into resumable shards.

    e036_switch_shards.py <swdir> <target_cpu_s> <f1_per_cpu_s> <surv_per_cpu_s>

Estimated cost of a mask = ref_scanned / f1_per_cpu_s + ref_survivors / surv_per_cpu_s (rates from the 60 s benchmark).
Shards never mix codes or layers; each (layer, code) group is cut into round(group cost / target) near-equal
contiguous pieces (sorted mask order).  Writes <swdir>/shards/<name>.txt (mask_list format) and <swdir>/shards.tsv
(name layer code masks est_cpu_s list scan switch refs wits).  Re-running with the same inputs gives the same shards.
"""
import os
import sys

SCAN = {6: ("artifacts/E023/c/scan6.txt", "artifacts/E023/c/switch_le6.txt"),
        7: ("artifacts/E023/b/scan7_c0.txt", "artifacts/E023/b/switch7_c0.txt")}


def main(swdir, target, f1r, svr):
    target, f1r, svr = float(target), float(f1r), float(svr)
    rows = {}
    with open(os.path.join(swdir, "weights.tsv")) as f:
        next(f)
        for line in f:
            c, m, L, _v, sv, sc, _k, _s = line.rstrip("\n").split("\t")
            rows.setdefault((int(L), int(c)), []).append((int(m), int(sc) / f1r + int(sv) / svr))
    os.makedirs(os.path.join(swdir, "shards"), exist_ok=True)
    out = []
    tot = 0.0
    for (L, c) in sorted(rows):
        ms = sorted(rows[(L, c)])
        refs = open(os.path.join(swdir, "refs_s%d_code%d.txt" % (L, c))).read().strip()
        wits = open(os.path.join(swdir, "wit_s%d_code%d.txt" % (L, c))).read().strip()
        G = sum(w for _m, w in ms)
        n = max(1, round(G / target))      # balanced: n near-equal contiguous pieces per (layer, code) group
        cur, cost, k = [], 0.0, 0

        def flush():
            nonlocal cur, cost, k
            name = "s%d_c%d_%02d" % (L, c, k)
            p = os.path.join(swdir, "shards", name + ".txt")
            with open(p, "w") as f:
                f.writelines("%d %d\n" % (c, m) for m in cur)
            out.append((name, L, c, len(cur), int(cost), p, SCAN[L][0], SCAN[L][1], refs, wits))
            cur, cost, k = [], 0.0, k + 1
        acc = 0.0
        for m, w in ms:
            cur.append(m)
            cost += w
            acc += w
            tot += w
            if k < n - 1 and acc >= G * (k + 1) / n:
                flush()
        if cur:
            flush()
    with open(os.path.join(swdir, "shards.tsv"), "w") as f:
        f.write("name\tlayer\tcode\tmasks\test_cpu_s\tlist\tscan\tswitch\trefs\twits\n")
        for r in out:
            f.write("\t".join(map(str, r)) + "\n")
    print("shards %d  masks %d  est_cpu_s %d" % (len(out), sum(r[3] for r in out), int(tot)))


if __name__ == "__main__":
    main(*sys.argv[1:5])
