#!/usr/bin/env python3
"""E036 (deliverable 2): exact comparison of the clean-room OBTM36 stage-2 tables (build/e036/indep_obtm36_stage2,
src/e036/indep_obtm36_stage2.cpp) with the production E020 tables Good_0..7^OBTM36 (src/e020/p2_obtm36.cpp).

    e036_stage2_compare.py <indep.json> <indep_layer_root> <out.json>

For every code c in {0, 18, 28, 46, 54, 56} and every layer t = 0..7:
  * exact layer sets: production Good_t(c) = Good_<=t(c) minus Good_<=t-1(c) (artifacts/E020/good36/d<t>), compared as
    sets of integers with the clean-room layer file: missing (production only) and extra (clean-room only) masks,
    counts, SHA-256 of the sorted canonical list ("%06x\\n" per mask);
  * cumulative files, bit for bit: the clean-room cumulative set Good_<=t(c) rendered in the E020 file format (same
    header text, "%06x" lines) must have the SHA-256 of the E020 file, which must equal its pin in
    results/E020/MANIFEST.sha256 (and the bytes must be identical).
Also: the clean-room seed C masks equal the SEED lines of artifacts/E020/p2_tables.txt (a data comparison), and the
cumulative sizes equal results/E020/p2_obtm36_stats.json good_sizes_cumulative.
Standard library only; imports nothing from scripts/ or src/.  Exit 0 PASS, 1 FAIL."""
import hashlib
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODES = (0, 18, 28, 46, 54, 56)
B = 7


def A(*p):
    return os.path.join(ROOT, *p)


def read_masks(path, header):
    out = []
    with open(path) as f:
        for ln in f:
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            out.append(int(ln, 16))
    if out != sorted(out) or len(set(out)) != len(out):
        raise SystemExit("not sorted / unique: " + path)
    return out


def body_sha(ms):
    return hashlib.sha256("".join("%06x\n" % m for m in ms).encode()).hexdigest()


def main(indep_json, root, out):
    t0 = time.time()
    ind = json.load(open(indep_json))
    pins = {}
    for ln in open(A("results/E020/MANIFEST.sha256")):
        p = ln.split()
        if len(p) == 2 and p[1].startswith("artifacts/good36/"):
            pins[p[1][len("artifacts/"):]] = p[0]
    stats = json.load(open(A("results/E020/p2_obtm36_stats.json")))["good_sizes_cumulative"]
    seeds = {}
    for ln in open(A("artifacts/E020/p2_tables.txt")):
        if ln.startswith("SEED"):
            _, c, a, b, cm = ln.split()
            seeds[int(c)] = (int(a), int(b), int(cm))
    seed_ok = all(seeds[c] == (0xFF0000, 0xFF, ind["seed_C_masks_tpr"][str(c)]) for c in CODES)
    per = {}
    tot_missing = tot_extra = tot_masks = files_equal = layers_equal = 0
    for c in CODES:
        prev = set()
        cum = []
        rows = []
        for t in range(B + 1):
            rel = "good36/d%d/good_masks_code%d.txt" % (t, c)
            pf = A("artifacts/E020", rel)
            raw = open(pf, "rb").read()
            prod_cum = read_masks(pf, True)
            prod_layer = sorted(set(prod_cum) - prev)
            if not prev <= set(prod_cum):
                raise SystemExit("production cumulative not monotone: " + rel)
            mine = read_masks(os.path.join(root, "layer%d" % t, "good_exact_code%d.txt" % c), False)
            s_p, s_m = set(prod_layer), set(mine)
            missing, extra = sorted(s_p - s_m), sorted(s_m - s_p)
            cum = sorted(set(cum) | s_m)
            rendered = ("# E020 Good_%d^obtm27(%d): canonical TPR wing masks (hex), %d masks\n" % (t, c, len(cum))
                        + "".join("%06x\n" % m for m in cum)).encode()
            row = {"t": t, "production_layer": len(prod_layer), "indep_layer": len(mine), "missing": len(missing),
                   "extra": len(extra), "layer_sha256_production": body_sha(prod_layer),
                   "layer_sha256_indep": body_sha(mine), "cumulative": len(cum),
                   "cumulative_equals_E020_stats": len(cum) == stats[str(c)]["good_obtm36"][t],
                   "e020_file_sha256": hashlib.sha256(raw).hexdigest(),
                   "e020_file_pin": pins.get(rel),
                   "rendered_file_sha256": hashlib.sha256(rendered).hexdigest(),
                   "rendered_bytes_identical": rendered == raw}
            row["layer_equal"] = (missing == [] and extra == [] and row["layer_sha256_production"] == row["layer_sha256_indep"])
            row["file_bit_for_bit"] = (row["rendered_bytes_identical"] and row["rendered_file_sha256"] == row["e020_file_sha256"]
                                       == row["e020_file_pin"])
            if missing or extra:
                row["examples"] = {"missing": ["%06x" % m for m in missing[:5]], "extra": ["%06x" % m for m in extra[:5]]}
            tot_missing += len(missing)
            tot_extra += len(extra)
            tot_masks += len(mine)
            layers_equal += row["layer_equal"]
            files_equal += row["file_bit_for_bit"]
            rows.append(row)
            prev = set(prod_cum)
        per[str(c)] = rows
    ok = (ind["status"] == "PASS" and seed_ok and tot_missing == 0 and tot_extra == 0 and layers_equal == 48
          and files_equal == 48 and all(r["cumulative_equals_E020_stats"] for v in per.values() for r in v))
    res = {
        "experiment": "E036-2 clean-room OBTM36 stage-2 tables Good_0..7 (O4) versus production E020",
        "clean_room_tool": "build/e036/indep_obtm36_stage2 (src/e036/indep_obtm36_stage2.cpp): own 96-sticker "
                           "geometry and 27 OBTM36 moves, TPR numbering fitted from artifacts/E012/p2_moves.json "
                           "(unique bijections, one turn convention), own exact pruning (start-ball radius 3), global "
                           "visited set; no code shared with src/e020/p2_obtm36.cpp, no artifacts/E020 input",
        "production": "artifacts/E020/good36/d0..d7 (src/e020/p2_obtm36.cpp obtm27 B=7), pins results/E020/MANIFEST.sha256",
        "indep_run": ind,
        "seed_lines_equal": seed_ok,
        "codes": per,
        "totals": {"layers_compared": 48, "layers_equal": layers_equal, "files_bit_for_bit": files_equal,
                   "masks_compared": tot_masks, "missing_masks": tot_missing, "extra_masks": tot_extra},
        "layer7": {str(c): {k: per[str(c)][7][k] for k in ("production_layer", "indep_layer", "missing", "extra",
                                                             "layer_sha256_indep", "e020_file_sha256")} for c in CODES},
        "o4_upgrade": "LOCAL_CERTIFIED -> INDEPENDENTLY_REPRODUCED (all layers 0..7, all 6 codes, exact sets)",
        "seconds": round(time.time() - t0, 1),
        "status": "PASS" if ok else "FAIL",
    }
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({"status": res["status"], **res["totals"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
